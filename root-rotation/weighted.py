# SPDX-License-Identifier: MIT
"""Finite independent check of the capped root-chain theorem.

Python 3.10+, standard library. No network or cryptographic operations.
The oracle prices every signer subset and every increasing chain. The
formula and greedy algorithm have no role in deriving the oracle prices.
Weights are indexed backward, with w[0] applied to the final root.
"""
from collections import Counter
from math import gcd


def signatures(n, i, j):
    """All attainable (classical,PQ) counts by threshold for one edge."""
    low = (1 << n) - 1

    def active(level):
        fresh = (1 << level) - 1
        return (low ^ fresh) | (fresh << n)

    before, after = active(i), active(j)
    union = before | after
    bucket = [set() for _ in range(n+1)]
    mask = union
    while mask:
        passing = min((mask & before).bit_count(), (mask & after).bit_count())
        bucket[passing].add(((mask & low).bit_count(), (mask >> n).bit_count()))
        mask = (mask - 1) & union
    for t in range(n-1, 0, -1):
        bucket[t].update(bucket[t+1])
    return bucket


def chains(n):
    """Every positive ordered partition of n, latest edge first."""
    for mask in range(1 << (n-1)):
        positions = [0]+[j for j in range(1, n) if mask & (1 << (j-1))]+[n]
        yield tuple(reversed(tuple(zip(positions, positions[1:]))))


def weight_tests(n, A, c):
    """Integer weights. The ratio c/A gives equality at every boundary."""
    g = gcd(A, c)
    tests = {tuple((A//g)**(n-j-1) * (c//g)**j for j in range(n)),
             tuple((1+c//A)**j for j in range(n))}
    if A >= c:
        tests.add((1,)*n)
    if A >= 2*c:
        tests.add(tuple(2**(n-j-1) for j in range(n)))
    return sorted(tests)


def greedy(n, t, a, A, c, p, h, cap):
    """Return latest edge first, or None if infeasible."""
    d = n-t
    edges = []
    j = n
    while j:
        base = a + A*j + c*t + (p-c)*max(0, j-d)
        if cap < base:
            return None
        i = max(0, j-h, j-d-(cap-base)//c)
        if i >= j:
            return None
        edges.append((i,j))
        j = i
    return tuple(edges)


def score(prices, path, weights):
    return sum(w*prices[step] for w,step in zip(weights,path))


def check(limit=8):
    stats = Counter()
    # Each tuple specifies a, A, c, p. These are abstract integer units.
    profiles = [(0,1,1,2), (9,3,2,3), (800,1280,64,3309),
                (0,1,2,7), (10,4,2,6)]
    for n in range(1, limit+1):
        plans = list(chains(n))
        opts = {(i,j):signatures(n,i,j) for i in range(n) for j in range(i+1,n+1)}
        stats['nonempty signer sets'] += sum((1 << (n+j-i))-1 for i,j in opts)
        for t in range(1, n+1):
            d = n-t
            for a,A,c,p in profiles:
                weights = weight_tests(n,A,c)
                assert all(len(w)==n and min(w)>0 and
                           all(A*y >= c*x for x,y in zip(w,w[1:])) for w in weights)
                prices = {}
                for (i,j),options in opts.items():
                    actual = a + A*j + min(c*x+p*y for x,y in options[t])
                    formula = a+A*j+c*t+(p-c)*max(0,j-d)+c*max(0,j-i-d)
                    assert actual == formula, (n,t,a,A,c,p,i,j)
                    prices[i,j] = actual
                    stats['edge prices'] += 1
                # Changes in the feasible set occur only at edge prices.
                caps = sorted({b for f in prices.values() for b in (f-1,f)})
                rows = [(max(j-i for i,j in plan),max(map(prices.get,plan)),
                         len(plan),[score(prices,plan,w) for w in weights]) for plan in plans]
                stats['chains priced'] += len(rows)
                for h in range(1,n+1):
                    for cap in caps:
                        stats['cap checks'] += 1
                        where = (n,t,a,A,c,p,h,cap)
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
    # The sufficient slope condition is sharp over the family.
    for A,c,w in [(1,2,(1,1)), (3,2,(2,1))]:
        n,t,a,p,h = 4,2,0,7,4
        prices = {(i,j):a+A*j+min(c*x+p*y for x,y in signatures(n,i,j)[t])
                  for i,j in [(1,4),(2,4),(0,1),(0,2)]}
        cap = prices[1,4]
        path = greedy(n,t,a,A,c,p,h,cap)
        alt = ((2,4),(0,2))
        assert path==((1,4),(0,1)) and max(prices.values())<=cap
        assert score(prices,alt,w)-score(prices,path,w)==A*w[1]-c*w[0]<0
        stats['counterexamples outside condition'] += 1
    return dict(stats)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(check())
