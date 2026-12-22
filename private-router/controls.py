# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Order dependence and rowwise lower bounds. All counts use synthetic cases."""
from itertools import combinations
import json
import router as r
from study import menu, generate, analyze


def easy(c):
    # One lower bound per row. With all other rows at 16 bits, which
    # width is necessary here? For a monotone table this bounds any plan.
    t = menu(c)
    n = len(c["weights"])
    if not r._passes(t, [16]*n):
        return None
    minimum = [4]*n
    for (i, j), vals in t.items():
        minimum[i] = max(minimum[i], min(b for b in r.BITS if vals[b, 16] > 0))
        minimum[j] = max(minimum[j], min(b for b in r.BITS if vals[16, b] > 0))
    return r._passes(t, minimum)


def reorder():
    total = wins = 0
    for selected in combinations(range(8), 3):
        for near in combinations([x for x in range(8) if x not in selected], 2):
            case = dict(weights=[[(1/32 if x in selected else -1/32 if x in near else -1/4)]
                                 + [0]*31 for x in range(8)],
                        box=[(3/4, 1)]+[(-1, 1)]*31, selected=selected)
            result = analyze(case, menu(case), exhaustive=False)
            if result["payload"] != 160 or result["greedy"] not in (160, 176):
                raise ArithmeticError("unexpected cost")
            total += 1
            wins += result["greedy"] > 160
    return {"distinct_labelings": total, "greedy_strictly_worse": wins}


if __name__ == "__main__":
    print(json.dumps(dict(order=reorder(),
                          fixtures=[easy(r.example(i)) for i in range(3)],
                          small=sum(easy(generate(i)) for i in range(31000, 31100)),
                          large=[easy(generate(i, 256, 128, 8))
                                 for i in range(42000, 42008)]), indent=2))
