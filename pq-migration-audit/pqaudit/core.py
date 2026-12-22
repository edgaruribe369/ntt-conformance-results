"""Offline audit of a complete request roster and normalized per-hop evidence."""
import csv
import re
from pathlib import Path

from .linkage import analyze

# RFC 10024 section 7. This policy deliberately recognizes only these hybrids.
_HYBRID = frozenset({"4587", "4588", "4589", "secp256r1mlkem768",
                     "x25519mlkem768", "secp384r1mlkem1024"})
_OTHER = frozenset({"23", "24", "25", "29", "30", "secp256r1", "secp384r1",
                    "secp521r1", "x25519", "x448", "none"})
# Zero is reserved for an unobserved slot. Other numeric values follow H, X, U.
_MISSING, _H, _X, _U = range(4)
_LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
_PERCENT = re.compile(r"[0-9]+(?:\.[0-9]+)?")


def _threshold(text):
    if not isinstance(text, str) or not _PERCENT.fullmatch(text):
        raise ValueError("target must be a plain decimal percentage from 0 to 100")
    whole, _, frac = text.partition(".")
    try:
        value = int(whole + frac)
    except ValueError:
        raise ValueError("percentage has too many digits") from None
    scale = 100 * 10 ** len(frac)
    if value > scale:
        raise ValueError("target must be between 0 and 100")
    return value, scale


def _read(path, headers, kind):
    try:
        with Path(path).open("r", encoding="utf-8", newline="") as stream:
            rows = csv.reader(stream, strict=True)
            if next(rows, None) != headers:
                raise ValueError(f"invalid {kind} CSV header")
            for fields in rows:
                if len(fields) != len(headers):
                    raise ValueError(f"invalid {kind} row width")
                if any(s != s.strip() or not s.isprintable() for s in fields):
                    raise ValueError(f"invalid {kind} field")
                if not fields[0]:
                    raise ValueError(f"empty request ID in {kind}")
                yield fields
    except (csv.Error, OSError, UnicodeError, TypeError):
        raise ValueError(f"cannot read {kind} as strict UTF-8 CSV") from None


def _classify(group, source, trust_reported):
    if source not in {"current", "reported", "unknown", "no-share"}:
        raise ValueError("invalid observation source")
    if source == "no-share":
        # A group from a previous connection cannot count as a fresh share.
        return _X
    if source == "unknown" or (source == "reported" and not trust_reported):
        return _U
    key = group.lower() if group.isascii() else ""
    if key in _HYBRID:
        return _H
    if key in _OTHER:
        return _X
    return _U


def audit(roster, observations, hops, target, max_moved=0, trust_reported=False):
    """Return aggregate counts without emitting paths, request IDs or group values.

    Both CSVs use the same fixed request population. Each request must traverse
    every required hop once. The caller must establish this independently.
    The optional misalignment budget models a within-cohort permutation of the
    second hop. Missing counts are included in the unknown count for each hop.
    """
    if not isinstance(hops, (list, tuple)) or not hops or any(
            not isinstance(h, str) or not _LABEL.fullmatch(h) for h in hops):
        raise ValueError("provide at least one valid hop label")
    index = {name: i for i, name in enumerate(hops)}
    if len(index) != len(hops):
        raise ValueError("duplicate required hop")
    if type(trust_reported) is not bool:
        raise ValueError("trust_reported must be a boolean")
    if type(max_moved) is not int or max_moved < 0 or (max_moved and len(index) != 2):
        raise ValueError("a positive integer movement budget needs exactly two hops")
    value, scale = _threshold(target)
    requests = {}
    for (rid,) in _read(roster, ["request_id"], "roster"):
        if rid in requests:
            raise ValueError("duplicate request in roster")
        requests[rid] = bytearray(len(index))
    n = len(requests)
    if not n:
        raise ValueError("empty request roster")
    if max_moved > n:
        raise ValueError("movement budget exceeds request population")
    required = (n * value + scale - 1) // scale
    counts = [[0] * 4 for _ in hops]
    for rid, hop, group, source in _read(
            observations, ["request_id", "hop", "group", "source"], "observations"):
        if rid not in requests or hop not in index:
            raise ValueError("observation outside the roster or required hops")
        pos = index[hop]
        if requests[rid][pos] != _MISSING:
            raise ValueError("duplicate request and hop observation")
        label = _classify(group, source, trust_reported)
        requests[rid][pos] = label
        counts[pos][label] += 1

    per_hop = {}
    for name, (_, h, x, u) in zip(hops, counts):
        missing = n - h - x - u
        per_hop[name] = dict(hybrid=h, other=x, unknown=u + missing, missing=missing)
    if len(hops) == 2:
        table = [0] * 9
        for left, right in requests.values():
            table[3 * ((left or _U) - 1) + (right or _U) - 1] += 1
        result = analyze([table], required, max_moved)
    else:
        lower = sum(row.count(_H) == len(hops) for row in requests.values())
        upper = sum(_X not in row for row in requests.values())
        verdict = "MEETS" if lower >= required else "BELOW" if upper < required else "UNRESOLVED"
        result = dict(requests=n, required=required, lower=lower, upper=upper,
                      decision=verdict, max_moved=0, first_ambiguous_budget=None)
    result.update(target_pct=target, hops=per_hop, trust_reported=trust_reported)
    return result
