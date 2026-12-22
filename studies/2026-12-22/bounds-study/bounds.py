"""Sharp all-hop counts for a fixed common request population. Edgar Uribe."""
import argparse
import csv
from pathlib import Path
import sys


def bounds(n, hops):
    """Each (hybrid, unknown) covers the same n units, once per hop."""
    if type(n) is not int or n <= 0 or not hops:
        raise ValueError("expected a positive request count and at least one hop")
    lower, upper = n, n
    for h, u in hops:
        if type(h) is not int or type(u) is not int or min(h, u) < 0 or h + u > n:
            raise ValueError("inconsistent hybrid and unknown counts")
        lower -= n - h
        upper = min(upper, h + u)
    return max(0, lower), upper


def read_data(source):
    rows = csv.reader(source, strict=True)
    if next(rows, []) != ["stratum", "hop", "requests", "hybrid", "unknown"]:
        raise ValueError("incorrect CSV header")
    groups = {}
    for line, fields in enumerate(rows, 2):
        stratum, hop, n, h, u = fields
        if any(not s or s.strip() != s for s in (stratum, hop)):
            raise ValueError(f"invalid label on line {line}")
        n, h, u = int(n), int(h), int(u)
        bounds(n, [(h, u)])
        count, group = groups.setdefault(stratum, (n, {}))
        if count != n or hop in group:
            raise ValueError(f"duplicate hop or inconsistent denominator on line {line}")
        group[hop] = h, u
    if not groups:
        raise ValueError("no observations")
    return groups


def estimate(source):
    groups = read_data(source)
    names = set(next(iter(groups.values()))[1])
    totals = {key: (0, 0) for key in names}
    total = low = high = 0
    for n, group in groups.values():
        if set(group) != names:
            raise ValueError("every stratum must report the same required hops")
        total += n
        a, b = bounds(n, group.values())
        low += a
        high += b
        for name, (h, u) in group.items():
            prev, missing = totals[name]
            totals[name] = prev + h, missing + u
    return total, bounds(total, totals.values()), (low, high)


def decide(interval, required):
    low, high = interval
    if low >= required:
        return "MEETS"
    if high < required:
        return "BELOW"
    return "UNRESOLVED"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", type=Path)
    p.add_argument("--required", type=int, required=True,
                   help="minimum number of requests required to meet the all-hop policy")
    args = p.parse_args()
    try:
        with args.csv.open(encoding="utf-8", newline="") as src:
            total, pooled, split = estimate(src)
        if not 0 <= args.required <= total:
            raise ValueError("required count must lie in [0, total requests]")
    except (ValueError, OSError, csv.Error) as exc:
        p.error(str(exc))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["view","requests","lower","upper","required","decision"])
    for name, interval in (("pooled", pooled), ("stratified", split)):
        writer.writerow([name,total,*interval,args.required,decide(interval,args.required)])


if __name__ == "__main__":
    main()
