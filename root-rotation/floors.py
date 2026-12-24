# SPDX-License-Identifier: MIT
"""All monotone PQ floors. Run with Python 3.10+ alongside weighted.py.

The oracle checks both endpoint thresholds and both PQ minima directly
on every subset of the union of endpoint keys. It never uses the proposed
price or predecessor formula to build the feasible set.
"""
from collections import Counter
from itertools import combinations_with_replacement

from weighted import chains, score, weight_tests


def options(n, i, j):
    """All (min quorum, PQ before, PQ after, old count, new count) tuples."""
    classical = (1 << n)-1

    def active(stage):
        fresh = (1 << stage)-1
        return (classical ^ fresh) | (fresh << n)

    old, new = active(i), active(j)
    union = old | new
    mask = union
    outcomes = set()
    while mask:
        before, after = mask & old, mask & new
        outcomes.add((min(before.bit_count(), after.bit_count()),
                      (before >> n).bit_count(), (after >> n).bit_count(),
                      (mask & classical).bit_count(), (mask >> n).bit_count()))
        mask = (mask - 1) & union
    return outcomes


def signer_cost(outcomes, t, left, right, c, p):
    return min(c*x+p*y for quorum, l, r, x, y in outcomes
               if quorum >= t and l >= left and r >= right)


def greedy(n, t, f, a, A, c, p, h, cap):
    path = []
    j = n
    while j:
        u = max(j-n+t, f[j])
        base = a+A*j+c*t+(p-c)*u
        if cap < base:
            return None
        i = max(0, j-h, u-(cap-base)//c)
        if i >= j:
            return None
        path.append((i,j))
        j = i
    return tuple(path)


def check(limit=5):
    stats = Counter()
    profiles = [(0,1,1,2), (9,3,2,3), (800,1280,64,3309),
                (0,1,2,7), (10,4,2,6)]
    for n in range(1,limit+1):
        plans = list(chains(n))
        opts = {(i,j):options(n,i,j) for i in range(n) for j in range(i+1,n+1)}
        stats['nonempty signer sets'] += sum((1 << (n+j-i))-1 for i,j in opts)
        for t in range(1,n+1):
            for f in combinations_with_replacement(range(t+1), n+1):
                if any(value > i for i,value in enumerate(f)):
                    continue
                stats['floor profiles'] += 1
                for a,A,c,p in profiles:
                    weights = weight_tests(n,A,c)
                    assert all(len(w)==n and min(w)>0 and
                               all(A*y >= c*x for x,y in zip(w,w[1:])) for w in weights)
                    prices = {}
                    for (i,j),outcomes in opts.items():
                        actual = a+A*j+signer_cost(outcomes,t,f[i],f[j],c,p)
                        u = max(j-n+t, f[j])
                        predicted = a+A*j+c*t+(p-c)*u+c*max(0,u-i)
                        assert actual==predicted, (n,t,f,a,A,c,p,i,j)
                        prices[i,j] = actual
                        stats['edge prices'] += 1
                    caps = sorted({b for v in prices.values() for b in (v-1,v)})
                    rows = [(max(j-i for i,j in path), max(map(prices.get,path)),
                             len(path), [score(prices,path,w) for w in weights])
                            for path in plans]
                    stats['chains priced'] += len(rows)
                    for h in range(1,n+1):
                        for cap in caps:
                            stats['cap checks'] += 1
                            where = (n,t,f,a,A,c,p,h,cap)
                            candidates = [row for row in rows if row[0]<=h and row[1]<=cap]
                            found = greedy(*where)
                            if not candidates:
                                assert found is None, where
                                continue
                            assert found and found[0][1]==n and found[-1][0]==0, where
                            assert all(0<j-i<=h and prices[i,j]<=cap for i,j in found), where
                            assert all(x[0]==y[1] for x,y in zip(found,found[1:])), where
                            assert min(row[2] for row in candidates)==len(found), where
                            stats['feasible caps'] += 1
                            for k,w in enumerate(weights):
                                assert score(prices,found,w)==min(row[3][k] for row in candidates), (where,w)
                                stats['weighted optima'] += 1
    # A decreasing floor can invalidate the proposed right-end-only cost.
    # n=3, t=1, i=1, j=2, f(1)=1, f(2)=0, c=1, p=5.
    assert signer_cost(options(3,1,2),1,1,0,1,5)==5
    assert signer_cost(options(3,1,2),1,0,0,1,5)==1
    return dict(stats)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(check())
