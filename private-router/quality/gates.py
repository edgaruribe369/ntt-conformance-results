# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact box bound for normalized top-k gate drift. All cases are synthetic."""
from itertools import product, permutations
import json
from math import exp, fsum, tanh
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import router as r
import study

S2 = r.S**2
LEVELS = r.BITS + (32,)  # 32 denotes the original reference, never a packed width


def drift_table(case):
    """Compute exact upper endpoints for every ordered pair of selected rows."""
    box = [(r._units(x), r._units(y)) for x, y in case["box"]]
    selected = case["selected"]
    changes = {}
    for i in selected:
        row = [r._units(w) for w in case["weights"][i]]
        for b in LEVELS:
            changes[i, b] = [0 if b == 32 else r._quant(w, b)-w for w in row]
    result = {}
    for i, j in permutations(selected, 2):
        raw = {(a, b): sum(max((u-v)*x, (u-v)*y)
                          for u, v, (x, y) in zip(changes[i, a], changes[j, b], box))
               for a, b in product(LEVELS, repeat=2)}
        result[i, j] = {(a, b): max(d for (s, t), d in raw.items() if s >= a and t >= b)
                        for a, b in product(r.BITS, repeat=2)}
    return result


def spread(table, bits):
    """Return D in units of 2^-40. The singleton-winner case has zero drift."""
    return max((t[bits[i], bits[j]] for (i, j), t in table.items()), default=0)


def passes(table, bits):
    # tanh(D/4) <= D/4. D <= 1/25 is sufficient for TV <= 1/100.
    return 25*spread(table, bits) <= S2


def softmax(values):
    peak = max(values)
    raw = [exp(v-peak) for v in values]
    return [v/fsum(raw) for v in raw]


def tv(p, q):
    return fsum(abs(x-y) for x, y in zip(p, q))/2


def observe(case, bits, table):
    """Numerical illustration at the box center, distinct from exact screening."""
    base, release = [], []
    center = [(x+y)/2 for x, y in case["box"]]
    for i in case["selected"]:
        row = case["weights"][i]
        base.append(fsum(w*h for w, h in zip(row, center)))
        release.append(fsum((r._quant(r._units(w), bits[i])/r.S)*h
                            for w, h in zip(row, center)))
    delta = tv(softmax(base), softmax(release))
    d = spread(table, bits)
    bound = tanh(d/(4*S2))
    if delta > bound + 1e-14:
        raise ArithmeticError("center calculation exceeds gate bound")
    return dict(bits=bits, payload_bytes=study.cost(case, bits), center_tv=delta,
                d_numerator=d, tv_bound=bound, passes=passes(table, bits))


def run_one(seed):
    case = study.generate(seed)
    menu, table = study.menu(case), drift_table(case)
    n = len(case["weights"])
    planned = study.analyze(case, menu, exhaustive=False)["bits"]
    uniforms = [[b]*n for b in r.BITS if r._passes(menu, [b]*n)]
    uniform = uniforms[0]
    # Fixed policy. Retain the original plan for excluded rows. Enumerate only
    # upward moves for winners. Prefer least payload, then lexicographic order.
    winners = case["selected"]
    candidates = []
    for widths in product(*[[b for b in r.BITS if b >= planned[i]] for i in winners]):
        bits = planned.copy()
        for i, b in zip(winners, widths):
            bits[i] = b
        if passes(table, bits):
            candidates.append(bits)
    promoted = min(candidates, key=lambda b: (sum(b), b), default=None)
    safe_uniform = next((b for b in uniforms if passes(table, b)), None)
    result = {"seed": seed}
    for name, bits in (("menu", planned), ("uniform", uniform),
                       ("guarded_menu", promoted), ("guarded_uniform", safe_uniform)):
        if bits is not None and not r._passes(menu, bits):
            raise ArithmeticError("membership failed")
        result[name] = None if bits is None else observe(case, bits, table)
    return result


def validate():
    # All 8 corners of 3 independent experts' outputs in [0,1] attain the
    # scalar mixture bound at the indicator of positive gate changes.
    p, q = softmax([0, 1, 2]), softmax([2, 0, 1])
    worst = max(abs(fsum((a-b)*x for a, b, x in zip(p, q, y)))
                for y in product((0, 1), repeat=3))
    if abs(worst-tv(p, q)) > 1e-14:
        raise ArithmeticError("mixture bound check failed")
    for d in (0, 0.01, 0.04, 1, 4, 20):
        if abs(tv(softmax([0, d/2]), softmax([d/2, 0]))-tanh(d/4)) > 1e-14:
            raise ArithmeticError("sharp two-winner example failed")
    # Independent oracle over all corners and every allowed complete-row choice.
    count = 0
    for seed in range(20):
        case = study.generate(61000+seed, n=4, d=2, k=3)
        table = drift_table(case)
        selected = case["selected"]
        errors = {}
        for h in product(*case["box"]):
            for i in selected:
                row = case["weights"][i]
                for b in LEVELS:
                    errors[h, i, b] = 0 if b == 32 else sum(
                        (round(w*2**(b-1))/2**(b-1)-w)*x for w, x in zip(row, h))
        for widths in product(r.BITS, repeat=3):
            bits = [4]*4
            for i, b in zip(selected, widths):
                bits[i] = b
            opts = [[b for b in LEVELS if b >= floor] for floor in widths]
            exact = 0
            for h in product(*case["box"]):
                for upgraded in product(*opts):
                    e = [errors[h, i, b] for i, b in zip(selected, upgraded)]
                    exact = max(exact, max(e)-min(e))
            if spread(table, bits) != exact*S2:
                raise ArithmeticError("spread differs from corner oracle")
            count += 1
    witness = dict(weights=[[1/32, 0], [-1/32, 0], [-1/4, 0]],
                   selected=[0, 1], box=[(64, 64), (0, 0)])
    if not r._passes(study.menu(witness), [4]*3):
        raise ArithmeticError("witness membership failed")
    return dict(corner_checks=count, sharpness_examples=6, scalar_output_corners=8,
                witness=observe(witness, [4]*3, drift_table(witness)))


def main():
    checks = validate()
    rows = [run_one(seed) for seed in range(31000, 31100)]
    summary = {}
    for key in ("menu", "uniform", "guarded_menu", "guarded_uniform"):
        values = [row[key] for row in rows if row[key] is not None]
        summary[key] = dict(releases=len(values), fallback=len(rows)-len(values),
                            certified=sum(v["passes"] for v in values),
                            center_tv_gt_1pct=sum(v["center_tv"] > .01 for v in values))
        for field in ("payload_bytes", "center_tv", "tv_bound", "d_numerator"):
            nums = [v[field] for v in values]
            summary[key][field] = dict(median=median(nums), maximum=max(nums))
    paired = [x for x in rows if x["guarded_menu"] and x["guarded_uniform"]]
    summary["paired"] = dict(count=len(paired), promoted=sum(
        x["guarded_menu"]["bits"] != x["menu"]["bits"] for x in paired),
        cheaper=sum(x["guarded_menu"]["payload_bytes"] < x["guarded_uniform"]["payload_bytes"]
                    for x in paired), median_promotion_bytes=median(
        x["guarded_menu"]["payload_bytes"] - x["menu"]["payload_bytes"] for x in paired))
    return dict(denominator=S2, checks=checks, summary=summary, rows=rows)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
