# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact joint optimum for small winner sets. Compare to full enumeration."""
from itertools import product
import json
from pathlib import Path
from statistics import median

import gates
from gates import r, study


def joint(case, menu, table):
    """Fix winner widths, then price each excluded row independently."""
    winners = case["selected"]
    n = len(case["weights"])
    excluded = [i for i in range(n) if i not in winners]
    best = None
    for choice in product(r.BITS, repeat=len(winners)):
        bits = [r.BITS[0]]*n
        for i, b in zip(winners, choice):
            bits[i] = b
        if not gates.passes(table, bits):
            continue
        for j in excluded:
            allowed = [b for b in r.BITS
                       if all(menu[i, j][bits[i], b] > 0 for i in winners)]
            if not allowed:
                break
            bits[j] = min(allowed)
        else:
            candidate = (study.cost(case, bits), tuple(bits))
            best = candidate if best is None else min(best, candidate)
    return best


def brute(case, menu, table):
    return min(((study.cost(case, bits), bits)
                for bits in product(r.BITS, repeat=len(case["weights"]))
                if r._passes(menu, bits) and gates.passes(table, bits)), default=None)


def counterexample():
    case = dict(weights=[[1/16, 0], [1/16, 0], [-1/16, 0]], selected=[0, 1],
                box=[(1, 1), (0, 0)])
    menu, table = study.menu(case), gates.drift_table(case)
    baseline = study.analyze(case, menu)["bits"]
    upgrades = [(study.cost(case, bits), bits)
                for bits in product(r.BITS, repeat=3)
                if bits[2] == baseline[2] and all(b >= a for a, b in zip(baseline, bits))
                and r._passes(menu, bits) and gates.passes(table, bits)]
    optimum = joint(case, menu, table)
    if (baseline != [4, 4, 8] or min(upgrades) != (6, (8, 8, 8))
            or optimum != (5, (8, 8, 4)) or brute(case, menu, table) != optimum):
        raise ArithmeticError("counterexample does not reproduce")
    return dict(membership_bits=baseline, promoted_bits=min(upgrades)[1],
                joint_bits=optimum[1], promoted_bytes=min(upgrades)[0], joint_bytes=optimum[0])


def main():
    source = json.loads(Path(__file__).with_name("gates.json").read_text(encoding="utf-8"))
    if [row["seed"] for row in source["rows"]] != list(range(31000, 31100)):
        raise ValueError("unexpected comparison cohort")
    rows = []
    for row in source["rows"]:
        case = study.generate(row["seed"])
        menu, table = study.menu(case), gates.drift_table(case)
        result = joint(case, menu, table)
        if result != brute(case, menu, table):
            raise ArithmeticError("joint optimum differs from the complete enumeration")
        if result is None:
            raise ArithmeticError("no qualifying release in the fixed comparison cohort")
        payload, bits = result
        observed = gates.observe(case, bits, table)
        promoted = row["guarded_menu"]["payload_bytes"]
        uniform = row["guarded_uniform"]["payload_bytes"]
        if payload > min(promoted, uniform):
            raise ArithmeticError("joint optimum exceeds a qualifying policy")
        rows.append(dict(seed=row["seed"], **observed, promotion_bytes=promoted,
                         uniform_bytes=uniform, saved_vs_promotion=promoted-payload,
                         saved_vs_uniform=uniform-payload))
    return dict(cases=len(rows), width_plans_per_case=27, brute_force_per_case=6561,
                exact_agreements=len(rows), counterexample=counterexample(),
                improved_vs_promotion=sum(a["saved_vs_promotion"] > 0 for a in rows),
                improved_vs_uniform=sum(a["saved_vs_uniform"] > 0 for a in rows),
                maximum_saving_vs_promotion=max(a["saved_vs_promotion"] for a in rows),
                total_saved_vs_promotion=sum(a["saved_vs_promotion"] for a in rows),
                combined_bytes={f: sum(a[f] for a in rows)
                                for f in ("payload_bytes", "promotion_bytes", "uniform_bytes")},
                median_bytes=median(a["payload_bytes"] for a in rows),
                maximum_center_tv=max(a["center_tv"] for a in rows),
                maximum_tv_bound=max(a["tv_bound"] for a in rows), rows=rows)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
