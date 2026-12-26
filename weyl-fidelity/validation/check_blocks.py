"""Block erasure tests. Run python3 -B check_blocks.py [--lp].

Standard checks use exact integers. The optional linear programs require
NumPy and SciPy, and compute the objective without the Fourier formula.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from argparse import ArgumentParser
from itertools import product
from math import gcd
from check_arithmetic import lines, powers


def weight(x, y, factors, modulus):
    # Missing direction (1,0), histogram argument a*y - b*x.
    ans = 1
    for p, power in factors:
        r = gcd(power, modulus)
        if r == 1:
            ans *= int(x % power == 0 and y % power == 0)
        else:
            ans *= int(x % (power // r) == 0)
            ans *= int(y % power == 0) - int(y % power == power//p)
        if not ans:
            break
    return ans


def witness(d, m, slope):
    # Apply a shear to both labels and directions to rotate the missing block.
    factors = powers(d)
    f = [(x,y,w) for x,y in product(range(d), repeat=2)
         if (w := weight(x, y-slope*x, factors, m))]
    assert f[0] == (0,0,1) and sum(w for x,y,w in f) == 0
    mass = sum(max(0,w) for x,y,w in f)
    assert mass == m * 2**(len(powers(m))-1)
    kept = []
    for a,b in lines(d):
        delta = [0]*d
        for x,y,w in f:
            delta[(a*y-b*x) % d] += w
        if (b-a*slope) % m:
            kept.append((a,b))
            assert not any(delta)
    assert kept
    return kept, mass


def solve_lp(d, kept):
    # Two arbitrary Bell distributions, each of mass one. Equate every
    # observed probability. Maximize the difference at the target label.
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    size = d*d
    ids = np.arange(size)
    x,y = divmod(ids, d)
    rows = [np.zeros(size,dtype=int), np.ones(size,dtype=int)]
    cols = [ids, size+ids]
    vals = [np.ones(size), np.ones(size)]
    for i,(a,b) in enumerate(kept):
        z = 2+i*d+(a*y-b*x)%d
        rows.extend([z,z])
        cols.extend([ids,size+ids])
        vals.extend([np.ones(size),-np.ones(size)])
    A = coo_matrix((np.concatenate(vals),
                    (np.concatenate(rows),np.concatenate(cols)))).tocsr()
    rhs = np.zeros(A.shape[0])
    rhs[:2] = 1
    obj = np.zeros(2*size)
    obj[0],obj[size] = -1,1
    result = linprog(obj,A_eq=A,b_eq=rhs,method='highs')
    assert result.success, result.message
    return -result.fun


def main(lp):
    exact = solved = 0
    worst = 0.0
    for d in list(range(2,33))+[36,42,45,48,60]:
        for m in range(2,d+1):
            if d%m:
                continue
            for slope in [0,1,d//2+1]:
                kept,mass = witness(d,m,slope)
                exact += 1
                if lp and d<=16 and slope==1:
                    gap = abs(solve_lp(d,kept) - 1/mass)
                    assert gap < 1e-8
                    worst = max(gap,worst)
                    solved += 1
    print(exact, 'exact missing-block witness checks passed')
    if lp:
        print(solved, 'independent LP checks passed, max absolute gap',worst)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--lp', action='store_true')
    main(parser.parse_args().lp)
