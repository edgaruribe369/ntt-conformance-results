"""Reconcile client and server aggregates with the predeclared 80/20 plan."""
from copy import deepcopy
import json
from pathlib import Path
import sys


def check(ok):
    if not ok:
        raise ValueError("Inconsistent compatibility experiment")


def audit(data):
    result = {}
    for mode in ("mixed", "hybrid_required"):
        r = data[mode]
        groups = r["counts"]
        check(set(groups) == {"hybrid_capable", "classical_only"})
        for kind, planned in (("hybrid_capable", 80), ("classical_only", 20)):
            row = groups[kind]
            check(set(row) == {"planned", "hybrid", "classical", "no_common_group"})
            check(all(type(x) is int and x >= 0 for x in row.values()))
            check(row["planned"] == planned == row["hybrid"] + row["classical"] + row["no_common_group"])
        check(groups["classical_only"]["hybrid"] == 0)
        if mode == "hybrid_required":
            check(all(row["classical"] == 0 for row in groups.values()))
        for key in ("accepted", "incompatible", "receipts"):
            check(type(r[key]) is int and r[key] >= 0)
        h = sum(row["hybrid"] for row in groups.values())
        c = sum(row["classical"] for row in groups.values())
        failed = sum(row["no_common_group"] for row in groups.values())
        check(r["accepted"] == r["receipts"] == h + c)
        check(failed == r["incompatible"] == 100 - h - c)
        result[mode] = dict(success_pct=h+c, hybrid_per_planned_pct=h,
                            hybrid_per_success_pct=100*h/(h+c) if h+c else None)
    return result


def controls(data):
    for field in ("accepted", "receipts", "incompatible", "planned", "hybrid"):
        copy = deepcopy(data)
        target = copy["hybrid_required"]
        if field in ("planned", "hybrid"):
            target = target["counts"]["hybrid_capable"]
        target[field] += 1
        try:
            audit(copy)
        except ValueError:
            continue
        raise AssertionError("Inconsistent record accepted")


if __name__ == "__main__":
    src = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("observed.json")
    data = json.loads(src.read_text())
    metrics = audit(data)
    controls(data)
    print(json.dumps(metrics, indent=2))
