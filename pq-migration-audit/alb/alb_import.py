#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Import one local AWS Application Load Balancer cohort into edge-only CSVs."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
import zlib


class InvalidLog(Exception):
    """Only aggregate diagnostics or file and line numbers. Never raw log text."""


FIELD = re.compile(r'("(?:[^"\\\r\n]|\\.)*"|[^"\s]+)(?: +|\Z)')
ACCESS_QUOTES = {13, 14, 18, 19, 20, *range(23, 30)}
SCOPED = {"https", "h2", "grpcs"}
EXCLUDED = {"http", "ws", "wss"}
MAX_BYTES = 1024 * 1024


def records(paths, kind, seen):
    """Parse the positional prefix. Keep opaque identifiers byte-equivalent."""
    is_access = kind == "access"
    quoted = ACCESS_QUOTES if is_access else {8}
    minimum, limit = (29, 30) if is_access else (12, 14)
    for index, path in enumerate(paths, 1):
        stat = path.stat()
        identity = (stat.st_dev, stat.st_ino)
        if not path.is_file() or identity in seen:
            raise InvalidLog("Repeated input file or non-regular file")
        seen.add(identity)
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rb") as stream:
            line = 0
            while raw := stream.readline(MAX_BYTES + 1):
                line += 1
                location = f"{kind} file {index}, line {line}"
                if len(raw) > MAX_BYTES or b"\x00" in raw:
                    raise InvalidLog(f"{location} has an invalid size or NUL")
                text = raw.decode("utf-8").rstrip("\r\n")
                start, row = 0, []
                while start < len(text) and len(row) < limit:
                    match = FIELD.match(text, start)
                    if not match:
                        raise InvalidLog(f"{location} has malformed fields")
                    token = match.group(1)
                    wrapped = token.startswith('"')
                    if token != "-" and wrapped != (len(row) + 1 in quoted):
                        raise InvalidLog(f"{location} has unexpected quoting")
                    row.append(token[1:-1] if wrapped else token)
                    start = match.end()
                if len(row) < minimum:
                    raise InvalidLog(f"{location} has a truncated prefix")
                row.extend(["-"] * (limit - len(row)))
                yield row, location


def group_like(value):
    """Admit short TLS-style labels and decimal codes. Never evaluate a policy."""
    if re.fullmatch(r"[0-9]{1,5}", value):
        return int(value) <= 65535
    return (re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,63}", value) is not None
            and not value.upper().startswith("TID_")
            and any(c.isdigit() for c in value))


def evidence(a, connections):
    key = a[29]                                  # Access field 30, never 18
    if key == "-":
        return "", "no_access_connection_id"
    if key not in connections:
        return "", "unmatched_connection_id"
    protocol, cipher, status, group = connections[key]
    if status != "Success":
        return "", "connection_not_successful"
    if "-" in (protocol, cipher) or not protocol.startswith("TLS"):
        return "", "missing_tls_metadata"
    if (protocol, cipher) != (a[15], a[14]):
        return "", "tls_metadata_mismatch"
    if group == "-":
        return "", "no_keyexchange"
    if not group_like(group):
        return "", "unusable_keyexchange"
    return group, None


def convert(access_paths, connection_paths, out):
    """Stream access rows, retaining only the connection index in memory."""
    seen, connections, elbs = set(), {}, set()
    reasons, excluded = Counter(), Counter()
    stats = dict(connection_rows=0, connections_without_id=0, connections_without_elb=0,
                 access_rows=0, requests=0, session_reused_requests=0, reported=0, unknown=0)

    def check_elb(value, location):
        elbs.add(value)
        if value == "-" or len(elbs) != 1:
            raise InvalidLog(f"{location} has missing access ELB or mixed load balancers")

    for c, location in records(connection_paths, "connection", seen):
        stats["connection_rows"] += 1
        if c[13] == "-":
            stats["connections_without_elb"] += 1
        else:
            check_elb(c[13], location)
        key = c[11]
        if key == "-":
            stats["connections_without_id"] += 1
            continue
        if key in connections:
            raise InvalidLog(f"{location} has a duplicate connection ID")
        connections[key] = c[4], c[5], c[10], c[12]

    with TemporaryDirectory(dir=out.parent) as stage:
        folder = Path(stage)
        with (folder / "roster.csv").open("w", encoding="utf-8", newline="") as r, \
             (folder / "observations.csv").open("w", encoding="utf-8", newline="") as o:
            roster, observations = csv.writer(r), csv.writer(o)
            roster.writerow(["request_id"])
            observations.writerow(["request_id", "hop", "group", "source"])
            for a, location in records(access_paths, "access", seen):
                stats["access_rows"] += 1
                check_elb(a[2], location)
                if a[0] in EXCLUDED:
                    excluded[a[0]] += 1
                    continue
                if a[0] not in SCOPED:
                    raise InvalidLog(f"{location} has an unsupported access type")
                stats["requests"] += 1
                stats["session_reused_requests"] += int(a[19] == "session-reused")
                rid = f"r{stats['requests']:09d}"
                group, reason = evidence(a, connections)
                source = "unknown" if reason else "reported"
                stats[source] += 1
                if reason:
                    reasons[reason] += 1
                roster.writerow([rid])
                observations.writerow([rid, "edge", group, source])

        if not stats["requests"]:
            raise InvalidLog(f"No in-scope requests in {stats['access_rows']} access rows")
        stats.update(excluded_by_type=dict(excluded), unknown_by_reason=dict(reasons))
        (folder / "summary.json").write_text(
            json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        out.mkdir(mode=0o700, exist_ok=False)
        for name in ("roster.csv", "observations.csv", "summary.json"):
            (folder / name).rename(out / name)
    return stats


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--access", required=True, type=Path, nargs="+", help="Local access logs")
    parser.add_argument("--connections", required=True, type=Path, nargs="+", help="Local connection logs")
    parser.add_argument("--out", required=True, type=Path, help="New local output directory")
    args = parser.parse_args(argv)
    try:
        summary = convert(args.access, args.connections, args.out)
    except InvalidLog as exc:
        print(f"Import stopped. {exc}.", file=sys.stderr)
        return 2
    except (OSError, EOFError, UnicodeError, zlib.error):
        print("Import stopped. Check UTF-8, gzip integrity, paths and a new output directory.",
              file=sys.stderr)
        return 2
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
