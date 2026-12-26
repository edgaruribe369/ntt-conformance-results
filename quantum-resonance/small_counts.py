"""Outward bounds for 3 or 4 uses. No floating point, truncation or fit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

H = 10**18


def enclose(weight, t, u):
    # Both models use a rank fraction on the 1/16 grid. A row of
    # length three is expanded by duplicating each likelihood.
    rows = {}
    for n in (3, 4):
        low = [F(0)]*17
        high = [F(0)]*17
        for word in product((0,1), repeat=n):
            w = prod(weight if a == 0 else 1-weight for a in word)
            bounds = []
            for a in word:
                b = isqrt(16*(t if a == 0 else u)*H*H//225)
                bounds.append(((H-b-1,H-b),(H+b,H+b+1)))
            for j, table in enumerate((low,high)):
                vals = [prod(z[j] for z in bits) for bits in product(*bounds)]
                vals = sorted(vals*(2**(4-n)), reverse=True)
                total = 0
                for i,val in enumerate(vals,1):
                    total += val
                    table[i] += w*F(total-i*H**n,16*H**n)
        rows[n] = low, high
    out = {}
    def opt(lower, upper):
        i = lower.index(max(lower))
        assert lower[i] > max(upper[:i]+upper[i+1:])
        return lower[i], upper[i], F(i,16)
    for n in [3,4]:
        out[n] = opt(*rows[n])
    out['matched'] = tuple((out[3][j]+out[4][j])/2 for j in [0,1])
    out['joint'] = opt(*[[(a+b)/2 for a,b in zip(rows[3][j],rows[4][j])]
                         for j in [0,1]])
    return out


def fmt(a,b):
    def decimal(x):
        i, r = divmod(abs(x), 10**12)
        return ('-' if x < 0 else '')+f'{i}.{r:012d}'
    return '['+decimal((a*10**12)//1)+', '+decimal(-((-b*10**12)//1))+']'


if __name__ == '__main__':
    A = enclose(F(1,2),1,9)
    B = enclose(F(4,5),3,13)
    for k in A:
        a,b = A[k],B[k]
        print(k,'A',fmt(*a[:2]), 'B',fmt(*b[:2]), 'A-B',fmt(a[0]-b[1],a[1]-b[0]),
              'qA='+str(a[2])+' qB='+str(b[2]) if len(a)==3 else 'separate q')
    assert A['matched'][1] < B['matched'][0]
    assert A['joint'][0] > B['joint'][1]
