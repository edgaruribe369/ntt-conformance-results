# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact small-state checks of independent retention for a binary count channel.

Run python3 -B noise.py | cmp - noise-results.json. Requires overlap.py and
NumPy. No sampled outcomes. The test computes orthogonal weights on labeled
reference bits and, separately, exact transitions on totals. At each n a grid
of 2n+1 points suffices for a polynomial of degree at most 2n.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
import numpy as np
from overlap import kernel, moments


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def spectrum(n, p, q, f, g):
    """Unnormalized basis phi_S = product_{i in S}(bit_i - mean_i).
    The norm squared is a product of variances. Transform one bit at a time,
    replacing (h(0),h(1)) by (mean of h, mean of h times centered bit).
    """
    count = 1 << (2*n)
    mu = [p]*n + [q]*n
    table = []
    for mask in range(count):
        r = (mask & ((1 << n)-1)).bit_count()
        s = (mask >> n).bit_count()
        table.append(f[r][s] - g[r][s])
    for i,m in enumerate(mu):
        stride = 1 << i
        for j in range(count):
            if not (j & stride):
                a,b = table[j],table[j+stride]
                table[j] = (1-m)*a + m*b
                table[j+stride] = m*(1-m)*(b-a)
    weights = [F(0)] * (2*n+1)
    for mask,num in enumerate(table):
        den = F(1)
        for i,m in enumerate(mu):
            if mask & (1 << i):
                den *= m*(1-m)
        weights[mask.bit_count()] += num*num / den
    check(weights[0]==0 and min(weights)>=0, "balanced nonnegative spectrum")
    return weights, [table[1 << i] for i in range(2*n)]


def group_pair(n, p, eta):
    """Joint distribution of first and second low totals from one group.
    For a single reference bit, mix an unchanged bit with two independent
    draws. Convolve this two-time distribution across n reference positions.
    """
    t = [[F(0)]*(n+1) for _ in range(n+1)]
    t[0][0] = F(1)
    fresh = [1-p,p]
    pair = [(a,b,fresh[a]*(eta*(a==b)+(1-eta)*fresh[b]))
            for a,b in product(range(2),repeat=2)]
    for i in range(n):
        u = [[F(0)]*(n+1) for _ in range(n+1)]
        for r,s in product(range(i+1),repeat=2):
            for a,b,v in pair:
                u[r+a][s+b] += t[r][s]*v
        t = u
    check(sum(map(sum,t))==1,"reference mass")
    return t


def direct(n, p, q, eta, f, g, low):
    """Compute all four laws from paired totals and fresh live randomness."""
    xp, xq = group_pair(n,p,eta), group_pair(n,q,eta)
    ll = [F(0)]*4
    for r,s,t,v in product(range(n+1),repeat=4):
        z = xp[r][t]*xq[s][v]
        if not z:
            continue
        for k,(first,second) in enumerate(product([f,g],repeat=2)):
            ll[k] += z*first[r][s]*second[t][v]
    check(ll[1]==ll[2],"AB and BA must agree")
    laws = [[x,low-x,low-x,1-2*low+x] for x in ll]
    check(all(min(law)>=0 and sum(law)==1 for law in laws),"output laws")
    diameter = max(sum(abs(x-y) for x,y in zip(left,right))/2
                   for left,right in product(laws,repeat=2))
    delta = ll[0]-ll[1]-ll[2]+ll[3]
    return delta,diameter


def profile(n, design, p, q):
    a = kernel(n,design)
    f = [[p*v for v in row] for row in a]
    g = [[q*v for v in col] for col in zip(*a)]
    p_mass = [comb(n,r)*p**r*(1-p)**(n-r) for r in range(n+1)]
    q_mass = [comb(n,r)*q**r*(1-q)**(n-r) for r in range(n+1)]
    def mean(h):
        return sum(p_mass[r]*q_mass[s]*h[r][s] for r,s in product(range(n+1),repeat=2))
    low = mean(f)
    check(mean(g)==low,"one-release equality")
    w,linear = spectrum(n,p,q,f,g)
    check(linear == [-low*(1-p)/n]*n + [low*(1-q)/n]*n,"singleton identities")
    check(w[1] == low**2 * ((1-p)/p+(1-q)/q)/n,"linear coefficient")
    if design=="product":
        check(sum(w[2:])==0,"product has no higher-degree energy")
    snapshots = []
    for j in range(2*n+1):
        eta = F(j,2*n)
        delta,diam = direct(n,p,q,eta,f,g,low)
        poly = sum(eta**i*v for i,v in enumerate(w))
        check(delta==poly,"direct sum and polynomial disagree")
        check(diam>=delta>=eta*w[1],"diameter bound")
        approx = moments(np.asarray(a,dtype=float),float(p),float(q),float(eta))
        for name,target in (("delta",delta),("floor",eta*w[1]),
                            ("diameter",diam),("low",low)):
            check(abs(approx[name]-float(target)) < 1e-11,name)
        if j in (0,n,2*n):
            snapshots.append(dict(eta=str(eta),delta=str(delta),diameter=str(diam)))
    return dict(n=n,design=design,p=str(p),q=str(q),low=str(low),
                weights=list(map(str,w)),snapshots=snapshots)


def main():
    points = [(F(1,2),F(1,2)),(F(3,4),F(3,4)),(F(1,4),F(2,3)),(F(2,5),F(3,5))]
    cases=[]
    for n in range(1,5):
        for design in (("product","rank","shift") if n==3 else ("product","rank")):
            for p,q in points:
                cases.append(profile(n,design,p,q))
    return dict(scope="Two groups with n independent reference bits per group. For each "
                      "case eta takes every j/(2n), j=0,...,2n. Exact rational checks "
                      "and overlap.moments at absolute tolerance 1e-11.",
                group_laws=[[str(p),str(q)] for p,q in points],
                spectra=len(cases),basis_terms=sum(4**c['n'] for c in cases),
                retention_checks=sum(2*c['n']+1 for c in cases),
                higher_degree_positive=sum(any(F(w)>0 for w in c['weights'][2:]) for c in cases),
                examples=[c for c in cases if c['n']==3 and c['p'] in ("3/4","1/4")])


if __name__ == "__main__":
    print(json.dumps(main(),indent=2))
