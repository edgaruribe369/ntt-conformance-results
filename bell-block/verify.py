# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact certificates, graph witnesses, minimax values and block costs."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations

# n, k, last A index, H indices, coefficients in order constant, A's, H's
CERT = [
    (4, 2, 1, [4], '2 1 1'),
    (8, 4, 3, [8], '6 11/4 1 1/4 1'),
    (9, 4, 3, [8], '9 4 11/8 3/8 1/2'),
    (10, 4, 3, [8,10], '55/4 23/4 7/4 1/2 1/4 5/4'),
    (10, 5, 3, [8,10], '12 6 2 3/4 1/2 3/2'),
    (11, 5, 4, [8], '33/2 63/8 111/40 39/40 11/80 1/10'),
    (12, 6, 5, [8], '165/8 11 31/8 63/40 37/120 1/48 1/15'),
]


def sectors(P):
    n = len(P)-1
    return [sum((-1)**(j-k)*comb(n-k,j-k)*2**k*P[k] for k in range(j+1))
            for j in range(n+1)]


def shadow(P, ell):
    n = len(P)-1
    return sum(p*sum((-1)**i*comb(k,i)*comb(n-k,ell-i)
                     for i in range(ell+1)) for k,p in enumerate(P))


def check_identity(n, k, m, indices, values):
    coeff = list(map(Q, values.split()))
    assert min(coeff)>0 and len(coeff)==1+m+len(indices)
    for i in range(n//2+1):
        P = [int(min(s,n-s)==i) for s in range(n+1)]
        row = sectors(P)[:m+1] + [shadow(P,j) for j in indices]
        assert sum(a*b for a,b in zip(row,coeff)) == P[k]
    return coeff[0]


def graph(n):
    if n == 8:
        return [116,232,209,178,13,11,7,14]
    lens = {5:{1}, 6:{1}, 7:{1}, 9:{1,3}, 10:{1,2,4},
            11:{1,3,6}, 12:{1,3,6}}
    size = n-1 if n in (6,7) else 12 if n==11 else n
    def edge(i,j):
        if n <= 4:
            return i==0 if n==3 else j-i==1
        return j==size or min(j-i,size-j+i) in lens[n]
    g = [0]*n
    for i,j in combinations(range(n),2):
        if edge(i,j):
            g[i] |= 1<<j
            g[j] |= 1<<i
    return g


def witness(g):
    n = len(g)
    assert all((g[i]>>j)&1 == (g[j]>>i)&1 for i in range(n) for j in range(n))
    assert all(v<1<<n and not v>>i&1 for i,v in enumerate(g))
    A = [0]*(n+1)
    P = [Q(0)]*(n+1)
    for s in range(1<<n):
        z, pivots = 0, {}
        for i,v in enumerate(g):
            if s>>i&1:
                z ^= v
                row = v & ~s
                while row and row.bit_length() in pivots:
                    row ^= pivots[row.bit_length()]
                if row:
                    pivots[row.bit_length()] = row
        A[(s|z).bit_count()] += 1
        P[s.bit_count()] += Q(1,2**len(pivots))
    assert sectors(P)==A and P==P[::-1]
    return A,P


def cost(A,f):
    n = len(A)-1
    return sum(a*f**(n-j)*((1-f)/3)**j for j,a in enumerate(A))


def partition(weights, f, b, N):
    """The supplied weights give unrestricted optima except at 7 (stabilizer)."""
    costs = [None]+[cost(weights[i],f) for i in range(1,b+1)]
    V = [Q(1)]
    for n in range(1,N+1):
        V.append(min(costs[k]*V[n-k] for k in range(1,min(n,b)+1)))
    return V


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    exceptional = {(n,k):check_identity(n,k,*args) for n,k,*args in CERT}
    exceptional[7,3] = Q(38,8)
    weights = {}
    for n in range(1,13):
        A,P = witness(graph(n))
        weights[n] = A
        for k in range(n//2+1):
            assert P[k]==exceptional.get((n,k), Q(comb(n,k),2**k))
        for f in [Q(0),Q(1,4),Q(1,2),Q(2,3),Q(99,100),Q(1)]:
            l = (4*f-1)/3
            assert cost(A,f)==sum(p*l**k*((1-l)/2)**(n-k) for k,p in enumerate(P))
        print(n, A)
    for f in (Q(9,10),Q(19,20),Q(99,100)):
        first = lambda v: next(i for i,a in enumerate(v) if a<=Q(1,20))
        print(f, 'global', first([f**i for i in range(501)]),
              'depth 1..6', [first(partition(weights,f,b,500)) for b in range(1,7)])
    f = Q(1,2)
    print('depth 1..6 at N=7, f=1/2', *(partition(weights,f,b,7)[-1] for b in range(1,7)))


if __name__ == '__main__':
    main()
