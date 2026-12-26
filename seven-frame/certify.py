# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Graph-basis check, symmetry obstruction, and exact cutoff examples."""
from fractions import Fraction as F
from itertools import product
from functools import reduce
from wheel import TERMS, GRAPH, EXPECTED
from basis import seed, inner, sign, PHASE
from packing import check, parity


def span(rows):
    masks = [0]
    for a in rows:
        masks += [x ^ a for x in masks]
    return masks


def sectors():
    # Action of i^|a&b| X^a Z^b on the graph basis, using real and
    # imaginary axes as separate indices. Accumulate real expectations.
    totals = [[0]*17 for _ in range(4)]
    for a,b in product(range(128), repeat=2):
        weight = (a|b).bit_count()
        if weight > 3:
            continue
        shift = b
        p = (a&b).bit_count()+2*(a&b).bit_count()
        for i,row in enumerate(GRAPH):
            if a>>i&1:
                shift ^= row
                p += (a&row).bit_count()
        coeff = [0]*9
        for d,row in enumerate(TERMS):
            for j,c in row.items():
                angle = p + (j>>7) + 2*parity(j,a)
                k = ((j&127)^shift) + 128*(angle%2)
                for e,target in enumerate(TERMS):
                    coeff[d+e] += c*(-1)**(angle//2)*target.get(k,0)
        for i,x in enumerate(coeff):
            for j,y in enumerate(coeff):
                totals[weight][i+j] += x*y
    for k in range(1,4):
        delta = {j:x-(3*totals[0][j] if k==3 else 0) for j,x in enumerate(totals[k])}
        assert {j:x for j,x in delta.items() if x} == EXPECTED[k-1]
    print("Pauli-sector polynomials confirmed in the graph basis.")
    return totals


def orbit():
    rows = [3,12,17,36,68]
    R = span(rows)
    assert len(set(R)) == 32
    v = {}
    for d,row in enumerate(TERMS):
        for j,c in row.items():
            x = j&127
            assert x in R and parity(x,34) == j>>7 and parity(x,32)==d%2
            v.setdefault(x,[]).append((c,d))
    least = 100
    for r,s in product(R,range(32)):
        # s is a linear functional in the row coordinates.
        if parity(R.index(r),s):
            continue
        a = [0]*9
        for q,x in enumerate(R):
            for b,i in v.get(x,[]):
                for c,j in v.get(x^r,[]):
                    a[i+j] += sign(q,s)*b*c
        m = next(i for i,z in enumerate(a) if z)
        assert not any(a[m+1::2])
        least = min(least,abs(a[m])-sum(F(abs(a[j]),128**((j-m)//2))
                                        for j in range(m+2,9,2)))
    assert least > F(9,10)
    print("528 symmetric residual overlaps, minimum leading margin", least)
    check(5)


def obstruction():
    v = seed()
    def overlap(r,s):
        return inner(v,{j^r:(a*sign(j,s),b*sign(j,s)) for j,(a,b) in v.items()})
    for s in range(1,128):
        if s.bit_count()%2==0:
            a,b,c = overlap(0,s)
            assert b==0 and (a+2*c)*(a+4*c)>0  # 2 <= x/u <= 4 (excludes x/u = 3 below)
    found = {}
    for t in range(1,64):
        if t.bit_count()%2:
            continue
        r = t + 64*((t.bit_count()//2)%2)
        for s in range(128):
            if not parity(r,s):
                a,b,c = overlap(r,s)
                found.setdefault(t.bit_count(),set()).add((a,b,c))
                assert (b and a==c==0) or (b==0 and (a+2*c)*(2*a+5*c)>0)
    print("Symmetric shift coefficients", [(k,sorted(v)) for k,v in found.items()])
    assert all((PHASE[i]^PHASE[j])%4==PHASE[i^j]%4 for i,j in product(range(4),repeat=2))
    assert PHASE[0] == 0 and reduce(int.__xor__,PHASE)==0


def examples(rows):
    for f in [F(1,2),F(7,10),F(9,10),F(99,100)]:
        l = (4*f-1)/3
        c = (1-l)/2
        h = l/c+c/l-1
        z = 1/(128*h)
        values = [sum(x*z**i for i,x in enumerate(row[::2])) for row in rows]
        N,A,B,C = values
        excess = ((4*h*h+16*h+11)*A+(2*h+5)*B+C-3*N)
        gain = -(l*c)**3*(l+c)*excess/(8*N)
        assert gain > 0 and excess <= -64*z**3
        print("cutoff", f, "z", z, "gain", gain, "approx", format(float(gain),".6g"))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    rows = sectors()
    orbit()
    obstruction()
    examples(rows)

