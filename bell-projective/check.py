# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent computational-basis check using signed integer polynomial packing.

The eight factors act on real five-qubit amplitudes. We expand paths
rather than use a graph-basis Pauli weight enumerator. All reduced matrices
are formed in the seven-qubit computational basis, with sqrt(128) omitted.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod

R = (3,12,17,36,68)
L = (18,30,2,9,0)
# Ordered by action on a column, rightmost first.
OPS = [(12,3,4),(6,2,-8),(31,1,2),(27,1,-1),
       (24,1,1),(15,1,1),(11,1,2),(10,1,-1)]
T = 1 << 96


def span(cols):
    masks = [0]
    for q in cols:
        masks.extend([x ^ q for x in masks])
    return masks


def parity(x):
    return x.bit_count() % 2


def column(i):
    """Directly expand the 256 paths of one column, evaluated at T."""
    labels = span(L)
    paths = [(i,1)]
    for k,d,m in OPS:
        assert parity(k & labels[k])
        paths += [(x^k, c * m * (-1)**parity(k & labels[x]) * T**d)
                  for x,c in paths]
    col = [0]*32
    for x,c in paths:
        col[x] += c
    return col


def basis():
    """Check translation covariance, orthogonality and the 4 coset sectors."""
    cols = [column(i) for i in range(32)]
    labels = span(L)
    norm = prod(1+m*m*T**(2*d) for _,d,m in OPS)
    for i,col in enumerate(cols):
        for j,x in enumerate(cols[0]):
            assert col[j^i] == x * (-1)**parity(j & labels[i])
        for j,v in enumerate(cols):
            assert sum(a*b for a,b in zip(col,v)) == (norm if i==j else 0)
    labels = span(R)
    assert len({y^z for y in labels for z in (0,1,4,5)}) == 128
    return cols[0],norm


def amplitudes(seed):
    """Apply graph phase, Walsh characters and the imaginary label bit."""
    labels = span(R)
    state = []
    for y in range(128):
        rim = [(y>>k)&1 for k in range(6)]
        edges = sum(b*(rim[(i+1)%6]+(y>>6)) for i,b in enumerate(rim))
        parts = [0,0]
        for mask,c in zip(labels,seed):
            parts[parity(mask&34)] += (-1)**(edges+parity(mask&y))*c
        state.append(tuple(parts))
    return state


def purity(state,cut):
    """Trace out complementary bits and sum squared reduced entries."""
    keep = span([1 << i for i in cut])
    drop = span([1 << i for i in range(7) if i not in cut])
    result = 0
    for x in keep:
        for y in keep:
            real = imag = 0
            for j in drop:
                a,b = state[x|j]
                c,d = state[y|j]
                real += a*c+b*d
                imag += b*c-a*d
            result += real*real + imag*imag
    return result


def unpack(n):
    """Each signed coefficient has magnitude well below T/2.

    The l1 bound of each amplitude is at most prod(1+|m|) < 2^13.
    Each purity contains exactly 2^14 products of four amplitudes.
    Thus 2^k times the sum over at most 35 cuts has l1 norm < 2^75.
    For k<=3, binomial inversion has row sums at most 57. Subtracting
    three copies of row zero leaves an upper bound of 2^82 even before
    dividing by 128^2. Hence signed radix decoding is unambiguous.
    """
    coeff = []
    for power in range(45):
        x = (n+T//2)%T-T//2
        if power % 2:
            assert x == 0
        else:
            coeff.append(x)
        n = (n-x)//T
    assert n == 0
    return coeff


def recompute():
    seed,norm = basis()
    state = amplitudes(seed)
    sectors = []
    for k in range(4):
        s = sum(purity(state,c) for c in combinations(range(7),k))
        assert (s*2**k) % 128**2 == 0
        a = s*2**k//128**2
        for j,b in enumerate(sectors):
            a -= comb(7-j,k-j)*b
        sectors.append(a)
    assert sectors[0] == norm**2
    sectors[3] -= 3*sectors[0]
    return [unpack(x) for x in sectors]


def transform(poly):
    # Return coefficients of (701+136y)^22 poly(6/(701+136y)).
    c = [0]*23
    for j,x in enumerate(poly):
        for k in range(23-j):
            c[k] += x*6**j*comb(22-j,k)*701**(22-j-k)*136**k
    return c


def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    rows = recompute()
    for row in rows:
        print(*row)
    n,a,b,c = rows
    assert not any(a)
    p,q = transform(b), transform(c)
    gain = [-7*x-y-2*z for x,y,z in zip(p,q,[0]+p)]
    assert not p[-1]
    assert all(x>0 for x in gain[:20]) and not any(gain[20:])
    for f in map(Q, ['1/2','7/10','9/10','99/100']):
        l = (4*f-1)/3
        c0 = (1-l)/2
        h = l/c0+c0/l-1
        z = 6/(136*h+565)
        den,b2,b3 = [sum(v*z**j for j,v in enumerate(row)) for row in (n,b,c)]
        assert den == prod(1+m*m*z**d for _,d,m in OPS)**2
        gap = -(l*c0)**3*(l+c0)*((2*h+5)*b2+b3)/(8*den)
        assert gap>0
        print(f,format(float(gap),'.12g'))


if __name__ == '__main__':
    main()
