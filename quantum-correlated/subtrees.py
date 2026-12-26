"""Independent finite checks for connected survival sets on a common tree.

Site i is bit 2**i. All exhaustive claims concern only the stated sizes.
Exact examples and packing checks use integer or rational arithmetic.
Tensor checks use seeded complex-valued NumPy arrays on a local CPU.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, sqrt
from random import Random

import numpy as np


def check(statement):
    if not statement:
        raise ArithmeticError("Subtree check failed")


def vertices(mask):
    return [i for i in range(mask.bit_length()) if (mask >> i) & 1]


def mass(w, S):
    return sum(w[i] for i in vertices(S))


def graph(n, edges):
    adj = [0]*n
    for i,j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def trees(n):
    # Enumerate edge sets, retaining only connected ones.
    for edges in combinations(combinations(range(n),2), n-1):
        adj = graph(n, edges)
        if connected(adj, 2**n-1):
            yield adj


def connected(adj, S):
    reached = S & -S
    while True:
        old = reached
        for i in vertices(old):
            reached |= adj[i] & S
        if reached == old:
            return S != 0 and reached == S


def rooted(adj, sets, root):
    depth = {root: 0}
    queue = [root]
    for v in queue:
        for i in vertices(adj[v]):
            if i not in depth:
                depth[i] = depth[v]+1
                queue.append(i)
    top = {S: min(vertices(S), key=depth.get) for S in sets}
    return [(S,top[S]) for S in sorted(sets,key=lambda S: -depth[top[S]])]


def cover(n, order, demands):
    w = [0]*n
    for S,i in order:
        w[i] += max(0, demands[S]-mass(w,S))
    return w


def disjoint_maximum(demands):
    # Independent subset DP over all unions of disjoint sets.
    values = {0: 0}
    for S,x in demands.items():
        if x > 0:
            for U,cost in list(values.items()):
                if U & S == 0:
                    values[U|S] = max(values.get(U|S,0),cost+x)
    return max(values.values())


def test_cover():
    rng = Random(9432)
    trees_checked = families = comparisons = 0
    for n in range(1,6):
        for adj in trees(n):
            trees_checked += 1
            sets = [S for S in range(1,2**n) if connected(adj,S)]
            orders = [rooted(adj,sets,i) for i in range(n)]
            def verify(costs):
                demands = dict(zip(sets,costs))
                best = disjoint_maximum(demands)
                for order in orders:
                    w = cover(n,order,demands)
                    check(sum(w) == best)
                    check(all(mass(w,S)>=x for S,x in demands.items()))
            if n <= 4:
                for costs in product((0,1), repeat=len(sets)):
                    verify(costs)
                    families += 1
                    comparisons += n
            for _ in range(8):
                verify([rng.randrange(101) for _ in sets])
                comparisons += n
    print(trees_checked, "labeled trees through five sites")
    print(families, "binary demand profiles through four sites")
    print(comparisons, "exact rooted covers matched independent packing optima")


def rational_root(x):
    r = F(isqrt(x.numerator),isqrt(x.denominator))
    check(r*r==x)
    return r


def examples():
    # Counts are designed, not observed frequencies.
    line = [1,3,6,12,24,16]
    star = [2,4,8,3,5,9]  # Site zero is the hub.
    yield "line", line, [2,3,3,6,6,2], [4,5,4,32,4], [1]*6, 2, F(7,11)
    yield "star", star, [4,10,20,10,11,14], [96,4,25,100], [2]*3+[1]*3, 3, F(15,23)
    yield "boundary star", star, [6,9,18,2,3,6], [0,4,9,36], [3]*3+[1]*3, 4, F(7,11)


def exact_examples():
    for name,sets,counts,weights,dual,den,expected in examples():
        n = len(weights)
        p = [F(x,sum(counts)) for x in counts]
        w = [F(x,sum(weights)) for x in weights]
        y = [F(x,den) for x in dual]
        # The packing weights certify F(w)^2 <= sum p_S^2/y_S by Cauchy.
        loads = [sum(v for v,S in zip(y,sets) if S & (1<<i)) for i in range(n)]
        check(all(v <= 1 for v in loads))
        check(all((1-v)*z==0 for v,z in zip(loads,w)))
        value = sum(a*rational_root(mass(w,S)) for a,S in zip(p,sets))
        check(value==expected and value**2==sum(a*a/b for a,b in zip(p,y)))
        # Each load certificate is a mixture of actual disjoint families.
        if n==5:
            packs = [[0,2,4],[1,3,5]]
        else:
            packs = [[3+i,(i+1)%3,(i+2)%3] for i in range(3)]
            if den==4:
                packs.append([0,1,2])
        check(all(not sets[i] & sets[j] for pack in packs for i,j in combinations(pack,2)))
        check([F(sum(i in pack for pack in packs),len(packs)) for i in range(6)] == y)
        uniform = sum(float(a)*sqrt(len(vertices(S))/n) for a,S in zip(p,sets))
        print(f"{name}: optimal {value}, uniform {uniform:.8f}")


TOL = 2e-9


def support(rho):
    eig, V = np.linalg.eigh(rho)
    check(np.all((abs(eig) < 1e-12) | (eig > 1e-8)))
    basis = V[:,eig>1e-10]
    return basis @ basis.conj().T


def branch(u, v, S):
    # Independently index surviving and erased tensor factors by submasks.
    keep = [i for i in range(len(u)) if i&S==i]
    lost = [i for i in range(len(u)) if not i&S]
    grid = np.add.outer(keep,lost)
    A, B = u[grid], v[grid]
    Q = np.eye(len(keep))-support(A @ A.conj().T)
    R = support(A.T @ A.conj())
    eta = np.linalg.svd(A @ B.conj().T @ Q,compute_uv=False).sum()
    projected = np.empty_like(v)
    projected[grid] = Q @ B @ R.T
    x = np.vdot(projected,projected).real
    check(abs(np.vdot(v,projected)-x)<TOL and eta**2<=x+TOL)
    return eta, x, projected


def excitation(w):
    u = np.zeros(2**len(w),complex)
    v = np.zeros_like(u)
    u[0] = 1
    v[2**np.arange(len(w))] = np.sqrt(w)
    return u,v


def test_states():
    rng = np.random.default_rng(25798)
    def z(size):
        return rng.normal(size=size)+1j*rng.normal(size=size)
    def unit(x):
        return x/np.linalg.norm(x)

    count = pairs = tight = 0
    for name,sets,counts,weights,_,_,expected in examples():
        n = len(weights)
        adj = graph(n,[(i-1 if n==5 else 0,i) for i in range(1,n)])
        family = [S for S in range(1,1<<n) if connected(adj,S)]
        check(all(S in family for S in sets))
        order = rooted(adj,family,0)
        optimal = np.array(weights)/sum(weights)
        for trial in range(21):
            if trial==0:
                u,v = excitation(optimal)
            else:
                u = z(2**n)
                if trial%4 == 1:  # product anchor
                    u = np.ones(1)
                    for _ in range(n):
                        u = np.kron(u,z(2))
                if trial%4 == 2:  # two computational basis components
                    u[1:-1] = 0
                if trial%4 == 3:  # sum of two product vectors
                    u = 0
                    for _ in range(2):
                        h = np.ones(1)
                        for _ in range(n):
                            h = np.kron(h,z(2))
                        u = u+h
                u = unit(u)
                v = z(2**n)
                v = unit(v-u*np.vdot(u,v))
            check(abs(np.vdot(u,v)) < TOL)
            rows = {S:branch(u,v,S) for S in family}
            count += len(rows)
            for S,T in combinations(family,2):
                if S&T==0:
                    check(abs(np.vdot(rows[S][2],rows[T][2])) < TOL)
                    pairs += 1
            demand = {S:rows[S][1] for S in family}
            w = np.array(cover(n,order,demand))
            check(abs(w.sum()-disjoint_maximum(demand)) < TOL and w.sum()<=1+TOL)
            w[0] += max(0.,1-w.sum())
            a,b = excitation(w)
            for S,(eta,x,_) in rows.items():
                check(x <= mass(w,S)+TOL)
                check(eta <= branch(a,b,S)[0]+TOL)
                if trial==0:
                    check(abs(eta-sqrt(mass(optimal,S))) < TOL)
                    tight += 1
            score = sum(rows[S][0]*c for S,c in zip(sets,counts))/sum(counts)
            check(score <= float(expected)+TOL)
            if trial==0:
                check(abs(score-float(expected)) < TOL)
    print(count,"survivor branches passed pointwise state domination")
    print(pairs,"disjoint projected-vector pairs passed")
    print(tight,"optimal single-excitation branch amplitudes passed")


if __name__ == "__main__":
    test_cover()
    exact_examples()
    test_states()
