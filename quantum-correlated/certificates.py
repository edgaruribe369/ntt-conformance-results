"""Integer bounds for the five-window example. No numerical optimizer needed."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

B = ((0, 1, 26, 100), (1, 20, 61, 26), (26, 61, 20, 1), (100, 26, 1, 0))


def certificate():
    rows = {}
    pairs = set()
    nstates = total = second = first = 0
    for z in product(range(4), repeat=5):
        weight = prod(B[a][b] for a, b in zip(z, z[1:]+z[:1]))
        if weight == 0:
            continue
        nstates += 1
        pairs.add((z[0], z[1]))
        total += weight
        score = 2*sum(z)-15
        first += score*weight
        second += score**2*weight
        r = rows.setdefault(z[1:], [0, 0, 0])
        for i in range(3):
            r[i] += weight*z[0]**i
    assert len(pairs) == 14 and first == 0
    radicals = [a*c-b*b for a, b, c in rows.values()]
    assert min(radicals) > 0
    scale = 10**12
    top = sum(isqrt(d*scale**2) for d in radicals)
    bot = isqrt(total*second*scale**2)
    lower = F(2*top, bot+1)
    upper = F(2*(top+len(rows)), bot)
    assert F(63468254, 10**8) < lower <= upper < F(63468255, 10**8)
    assert lower**2 > F(2, 5)
    print("Supported strings and fibers:", nstates, len(rows))
    print("Total mass and unnormalized second moment:", total, second)
    print("Local dimension:", len(pairs))
    print("Integer-enclosed amplitude in (0.63468254, 0.63468255)")
    return float(lower)


if __name__ == "__main__":
    certificate()
