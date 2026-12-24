#!/usr/bin/env python3
"""Offline, memory-only HTTP/1.1 fixture for bounded sequential file assembly."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from http.client import HTTPResponse
from io import BytesIO
from itertools import combinations
from pathlib import Path
import re

STRONG_ETAG = re.compile(r'"[!#-~]*"')
RANGE = re.compile(r"bytes=([0-9]+)-([0-9]+)")
CONTENT_RANGE = re.compile(r"bytes ([0-9]+)-([0-9]+)/([0-9]+)")


class InMemoryResponse:
    """Supply response bytes to Python's standard HTTP message parser."""

    def __init__(self, wire):
        self.wire = wire

    def makefile(self, mode):
        assert mode == "rb"
        return BytesIO(self.wire)


@dataclass(frozen=True)
class Partial:
    tag: str = ""
    total: int = 0
    data: bytes = b""


def encode_status(status, headers, body):
    phrase = {200: "OK", 206: "Partial Content", 416: "Range Not Satisfiable"}[status]
    fields = {"Content-Length": str(len(body)), **headers}
    head = f"HTTP/1.1 {status} {phrase}\r\n"
    head += "".join(f"{key}: {value}\r\n" for key, value in fields.items())
    return (head + "\r\n").encode("ascii") + body


def request_headers(requested, if_range=""):
    first, last = requested
    headers = {"Accept-Encoding": "identity", "Range": f"bytes={first}-{last}"}
    if if_range:
        assert first > 0 and STRONG_ETAG.fullmatch(if_range)
        headers["If-Range"] = if_range
    return headers


def mock_response(raw, headers, ignore_range=False):
    """Respond like the deliberately simple fixture origin."""
    tag = '"' + sha256(raw).hexdigest() + '"'
    assert headers["Accept-Encoding"] == "identity"
    start, last = map(int, RANGE.fullmatch(headers["Range"]).groups())
    if ignore_range or headers.get("If-Range", tag) != tag:
        return encode_status(200, {"ETag": tag}, raw)
    if start >= len(raw):
        return encode_status(416, {"Content-Range": f"bytes */{len(raw)}"}, b"")
    last = min(last, len(raw)-1)
    return encode_status(206, {
        "ETag": tag,
        "Content-Range": f"bytes {start}-{last}/{len(raw)}",
    }, raw[start:last+1])


def receive(wire, partial, requested, budget, max_object):
    """Only return a longer contiguous representation after a valid response.

    Return the untrusted assembly, content bytes consumed, and response status.
    The finite fixture requires a Content-Length and only accepts identity coding.
    """
    response = HTTPResponse(InMemoryResponse(wire))
    response.begin()
    status = response.status
    if status == 416:
        response.close()
        return Partial(), 0, status
    if status not in (200, 206):
        raise ValueError("unexpected response status")
    if response.getheader("Content-Encoding", "identity") != "identity":
        raise ValueError("unexpected content coding")
    length = int(response.getheader("Content-Length"))
    if length <= 0:
        raise ValueError("invalid content length")
    tag = response.getheader("ETag", "")
    strong = STRONG_ETAG.fullmatch(tag)
    if status == 206:
        fields = CONTENT_RANGE.fullmatch(response.getheader("Content-Range", ""))
        if not fields:
            raise ValueError("missing or unsupported Content-Range")
        first, last, total = map(int, fields.groups())
        if not strong or (partial.tag and partial.tag != tag):
            raise ValueError("missing or mismatched strong validator")
        if partial.data and partial.total != total:
            raise ValueError("representation length changed")
        if not first == requested[0] == len(partial.data) or last > requested[1]:
            raise ValueError("range does not align with the retained bytes")
        if not first <= last < total or length != last-first+1:
            raise ValueError("invalid range length")
        prefix = partial.data
    else:
        total = length
        prefix = b""
    if total > max_object:
        raise ValueError("object exceeds client's root cap")
    body = response.read(min(length, budget))
    response.close()
    if len(body) != min(length, budget):
        raise ValueError("short response")
    assembly = prefix + body
    if len(assembly) != total and not strong:
        return Partial(), len(body), status
    return Partial(tag, total, assembly), len(body), status


def run(files, calendar, cache):
    """Use one retained prefix for the next file, with finite window budgets."""
    version = 0
    partial = Partial()
    statuses = Counter()
    retained = []
    completed = []
    for remaining in calendar:
        while remaining and version < len(files):
            requested = (len(partial.data), len(partial.data)+remaining-1)
            wire = mock_response(files[version], request_headers(requested, partial.tag))
            partial, spent, status = receive(wire, partial, requested, remaining, 512_000)
            assert spent > 0 and status == 206
            statuses[status] += 1
            remaining -= spent
            if len(partial.data) == partial.total:
                assert partial.data == files[version]
                completed.append(partial.data)
                version += 1
                partial = Partial()
        if cache and partial.data:
            partial = Partial(partial.tag, partial.total, partial.data[:cache])
        else:
            partial = Partial()
        retained.append(len(partial.data))
    return version, tuple(retained), statuses[206], completed


def test_fallback():
    old = b'{"key":123}'
    changed = b'{ "key": 123 }'
    requested = (0, 3)
    wire = mock_response(old, request_headers(requested))
    prefix, count, code = receive(wire, Partial(), requested, 4, 512)
    assert count == 4 and code == 206 and prefix.data == old[:4]
    # A change in harmless JSON formatting can change the representation.
    requested = (4, 11)
    wire = mock_response(changed, request_headers(requested, prefix.tag))
    retry, count, code = receive(wire, prefix, requested, 8, 512)
    assert code == 200 and count == 8 and retry.data == changed[:8]
    assert retry.tag != prefix.tag
    requested = (len(retry.data), len(changed)-1)
    wire = mock_response(changed, request_headers(requested, retry.tag))
    full, _, code = receive(wire, retry, requested, 512, 512)
    assert code == 206 and full.data == changed
    # Origins are permitted to ignore a Range even with the same tag.
    wire = mock_response(old, request_headers((4, 30), prefix.tag), ignore_range=True)
    full, count, code = receive(wire, prefix, (4, 30), 512, 512)
    assert code == 200 and count == len(old) and full.data == old
    # 416 means a failed range. A later retry must start at zero.
    requested = (len(old), len(old) + 9)
    wire = mock_response(old, request_headers(requested))
    retry, count, code = receive(wire, Partial(), requested, 10, 512)
    assert code == 416 and count == 0 and retry.data == b""
    wire = encode_status(200, {}, old)
    retry, count, code = receive(wire, Partial(), (0, 3), 4, 512)
    assert not retry.data and count == 4 and code == 200


def test_required_response_fields():
    raw = b"abcdefgh"
    requested = (0, 3)
    for headers, maximum in (
        ({"ETag": 'W/"same"', "Content-Range": "bytes 0-3/8"}, 8),
        ({"ETag": '"same"', "Content-Range": "bytes 1-4/8"}, 8),
        ({"ETag": '"same"', "Content-Range": "bytes 0-3/*"}, 8),
        ({"ETag": '"same"', "Content-Range": "bytes 0-3/8"}, 7),
        ({"ETag": '"same"', "Content-Range": "bytes 0-3/8", "Content-Encoding": "gzip"}, 8),
    ):
        try:
            receive(encode_status(206, headers, raw[:4]), Partial(), requested, 4, maximum)
        except ValueError:
            continue
        raise AssertionError("the fixture accepted a response outside its profile")


def ordered_windows(low, high, nlow, nhigh):
    for low_at in combinations(range(nlow+nhigh), nlow):
        low_at = frozenset(low_at)
        yield tuple(low if i in low_at else high for i in range(nlow+nhigh))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--production", type=Path)
    parser.add_argument("--staging", type=Path)
    parser.add_argument("--smoke",action="store_true",help="Run local response field checks only")
    args = parser.parse_args()
    test_fallback()
    test_required_response_fields()
    if args.smoke:
        print("HTTP response fixture checks passed")
        return
    if args.production is None or args.staging is None:
        parser.error("provide both archive directories, or use --smoke")
    courses = [
        ("production", args.production, (7000, 17000, 4, 4), 1021, (29, 61, 70)),
        ("staging", args.staging, (5300, 8500, 5, 5), 922, (48, 231, 252)),
    ]
    for name, folder, windows, threshold, expected in courses:
        files = [(folder/f"{index}.root.json").read_bytes() for index in range(2,17)]
        for cache, expected_count in zip((0, threshold-1, threshold), expected, strict=True):
            ends = Counter()
            request_count = 0
            peak = 0
            for window in ordered_windows(*windows):
                version, retained, count, _ = run(files, window, cache)
                ends[version+1] += 1
                request_count += count
                peak = max(peak, *retained)
            assert ends[16] == expected_count
            print(name, cache, "end versions", dict(sorted(ends.items())),
                  "observed max retained", peak, "simulated HTTP 206s", request_count)


if __name__ == "__main__":
    main()
