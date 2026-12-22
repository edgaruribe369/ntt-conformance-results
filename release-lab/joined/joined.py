# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline intersections on fixed public TLS, retry and adapter observations."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parents[1] / "studies" / "2026-12-22"
if not STUDIES.exists():  # Parallel staging tree
    STUDIES = HERE.parents[2] / "public-v2" / "studies" / "2026-12-22"
EXPECTED = {
    "pool-study/observed.csv": "fac945824b172c4ff8c2b0a46ddc2a830396906ef735cd4182dab7d0856f221a",
    "hops-study/observed.json": "62d0199a1104de7b0bcb8abc16b45481e181594cc55d04b06cd643661b413ccb",
    "retry-study/holdout/cases.json": "0d59ff7240d33be61fc11368d4d3e01b4366c06e8fa33c7516f2cdc272003fa1",
    "profiles.json": "66dae36e305ece8aa22153263f340cb7bcf226eab2681ad1155496ac6b6c9925",
}


def read(path, key):
    data = path.read_bytes()
    if sha256(data).hexdigest() != EXPECTED[key]:
        raise ValueError("Input differs from recorded revision: " + key)
    return data.decode("utf-8")


def bounds(n, a, b):
    """Sharp possible count of both successes given just n and two margins."""
    if not (0 <= a <= n and 0 <= b <= n):
        raise ValueError("Impossible margins")
    return max(0, a + b - n), min(a, b)


def stats(rows):
    # Rows are (stratum, first predicate, second predicate, multiplicity).
    groups = defaultdict(Counter)
    for k, a, b, f in rows:
        groups[k][a, b] += f
    out = Counter()
    for table in groups.values():
        n = sum(table.values())
        a = table[True, True] + table[True, False]
        b = table[True, True] + table[False, True]
        low, high = bounds(n, a, b)
        out.update(dict(n=n, first=a, second=b, both=table[True, True],
                        first_only=table[True, False], second_only=table[False, True],
                        neither=table[False, False], low=low, high=high, strata=1))
    if not out:
        raise ValueError("Empty cohort")
    return dict(out)


def at_least(lo, hi, target):
    return "PASS" if lo >= target else "BELOW" if hi < target else "UNRESOLVED"


def phase_ranges(rows, width):
    """Margins by floor((zero-based ordinal + phase)/width), clipped at ends."""
    if type(width) is not int or width < 1:
        raise ValueError("Need a positive integer width")
    n = len(rows)
    x, y = (list(accumulate(v, initial=0)) for v in zip(*rows))
    for phase in range(width):
        lo = hi = start = 0
        while start < n:
            end = min(n, width - phase if start == 0 else start + width)
            least, most = bounds(end - start, x[end] - x[start], y[end] - y[start])
            lo += least
            hi += most
            start = end
        yield lo, hi


def pool(text):
    schedules = defaultdict(dict)
    for r in csv.DictReader(text.splitlines()):
        records = schedules[r["schedule"]]
        i = int(r["request"])
        if i in records:
            raise ValueError("Repeated request")
        records[i] = (r["front_group"] == "H", r["back_group"] == "H")
    result = {}
    for name, records in schedules.items():
        if set(records) != set(range(1, 1001)):
            raise ValueError("Request roster")
        ordered = [records[i] for i in sorted(records)]
        m = stats((None, a, b, 1) for a, b in ordered)
        m["margins_at_930"] = at_least(m["low"], m["high"], 930)
        m["joined_at_930"] = at_least(m["both"], m["both"], 930)
        m["widths"] = {}
        for w in (41, 42, 50, 100):
            intervals = list(phase_ranges(ordered, w))
            decisions = Counter(at_least(lo, hi, 930) for lo, hi in intervals)
            if any(not lo <= m["both"] <= hi for lo, hi in intervals):
                raise ValueError("Joined count outside interval")
            m["widths"][str(w)] = dict(min_low=min(a for a, b in intervals),
                                      max_high=max(b for a, b in intervals),
                                      resolved_phases=w-decisions["UNRESOLVED"])
        # Reassign intact original pairs to buckets, without changing any outcomes.
        permuted = [ordered[37 * i % 1000] for i in range(1000)]
        m["stride_37_width_41_resolved_phases"] = sum(
            at_least(lo, hi, 930) != "UNRESOLVED" for lo, hi in phase_ranges(permuted, 41))
        result[name] = m
    return result


def shard_label(events, side):
    # Independent translation of the published shard policy, without expected labels.
    plan = {"left": ("alpha", "beta"), "right": ("gamma", "delta")}[side]
    attempts = defaultdict(list)
    for e in events:
        if e["shard"] not in ("left", "right"):
            raise ValueError("Unassigned event")
        if e["shard"] != side:
            continue
        if (set(e) != {"run", "shard", "case", "attempt", "outcome"}
                or e["run"] != "demo-1" or e["case"] not in plan
                or type(e["attempt"]) is not int):
            return "BLOCK"
        attempts[e["case"]].append((e["attempt"], e["outcome"]))
    label = "CLEAN"
    for case in plan:
        seq = sorted(attempts[case])
        if seq == [(1, "FAIL"), (2, "PASS")]:
            label = "RECOVERED"
        elif seq != [(1, "PASS")] and not (case == "gamma" and seq == [(1, "SKIP")]):
            return "BLOCK"
    return label


def retry(reports):
    pairs = Counter()
    signatures = defaultdict(Counter)
    by_view = defaultdict(list)
    for r in reports:
        events = r["events"]
        a, b = [shard_label(events, side) for side in ("left", "right")]
        label = ("BLOCK" if "BLOCK" in (a, b) else
                 "RECOVERED" if "RECOVERED" in (a, b) else "CLEAN")
        if label != r["expected"]:
            raise ValueError("Label mismatch: " + r["name"])
        pairs[a, b] += 1
        # Match the source projection, including its rule for equal attempt numbers.
        latest = {}
        for e in events:
            item = (e["attempt"], e["outcome"])
            latest[e["case"]] = max(latest.get(e["case"], item), item)
        final = tuple(sorted((name, last[1]) for name, last in latest.items()))
        signatures[final][label] += 1
        counts = tuple(sorted((e["shard"], e["outcome"]) for e in events))
        for key, group in (("all", None), ("final", final), ("shard_outcomes", counts)):
            by_view[key].append((group, a != "BLOCK", b != "BLOCK", 1))
    mixed = [dict(final=dict(k), labels=dict(c)) for k, c in signatures.items()
             if c["BLOCK"] and c["CLEAN"] + c["RECOVERED"]]
    return dict(matrix=[dict(left=a, right=b, n=n) for (a, b), n in sorted(pairs.items())],
                allow_retries={k: stats(v) for k, v in by_view.items()},
                clean_only=stats((None, a == "CLEAN", b == "CLEAN", n)
                                 for (a, b), n in pairs.items()),
                mixed_final_views=mixed,
                min_errors_final_only=sum(min(c["BLOCK"], c["CLEAN"] + c["RECOVERED"])
                                          for c in signatures.values()))


def models(doc):
    # First predicate is baseline pass. Second is candidate failure at 99%.
    groups = defaultdict(list)
    decisions = defaultdict(Counter)
    for pair in doc["pairs"]:
        group = pair["cohort"]
        rows = [((pair["base"], pair["adapter"], n), 100*x <= n, 100*y > n, f)
                for n, x, y, f in pair["cells"]]
        groups[group].extend(rows)
        m = stats(rows)
        before = "HOLD" if m["low"] else "UNRESOLVED" if m["high"] else "PASS"
        after = "HOLD" if m["both"] else "PASS"
        decisions[group][before + "_to_" + after] += 1
    return {k: dict(new_failures=stats(rows), zero_new_per_pair=dict(decisions[k]))
            for k, rows in groups.items()}


def study(studies=STUDIES):
    pooled, fresh, reports = [read(studies / key, key) for key in (
        "pool-study/observed.csv", "hops-study/observed.json", "retry-study/holdout/cases.json")]
    profile = read(HERE.parent / "paired" / "profiles.json", "profiles.json")
    rows = json.loads(fresh)["rows"]
    h = "X25519MLKEM768"
    return dict(pooled_tls=pool(pooled),
                fresh_tls=stats((None, r["front"] == h, r["back"] == h, 1) for r in rows),
                retry=retry(json.loads(reports)), models=models(json.loads(profile)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--studies", type=Path, default=STUDIES)
    args = ap.parse_args()
    print(json.dumps(study(args.studies), indent=2, sort_keys=True))
