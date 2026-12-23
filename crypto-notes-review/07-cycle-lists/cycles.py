"""Exact counts for labelled cycles with a common restricted palette.

Python 3.11+. Bits in a mask follow the original edge order. Each component
advances by two. No graph library, network or floating point arithmetic.
"""
from itertools import product
from collections import Counter
from math import comb, gcd, prod
import json
from pathlib import Path
import argparse


def components(n):
    if n < 3:
        raise ValueError('a simple cycle requires at least three edges')
    count = gcd(2, n)
    return [tuple((a + 2*j) % n for j in range(n//count)) for a in range(count)]


def gaps(order, mask):
    marks = [j for j,i in enumerate(order) if mask >> i & 1]
    return tuple((k-j) % len(order) or len(order)
                 for j,k in zip(marks, marks[1:]+marks[:1]))


def h(d,q,s):
    return (s*(q-1)**d + (q-s)*(-1)**d)//q


def count_component(m,ds,q,s):
    if not ds:
        return (q-1)**m + (q-1)*(-1)**m
    return prod(h(d,q,s) for d in ds) + (s-1)*(-1)**m


def formula(n,mask,q,s):
    if mask < 0 or mask >= (1<<n) or not 2 <= s < q:
        raise ValueError('invalid mask or palette')
    return prod(count_component(len(c), gaps(c,mask), q,s) for c in components(n))


def extremes(m,k,q,s):
    """Min, max, and numbers of placements attaining each for a component."""
    if not 0 <= k <= m or m < 2 or not 2 <= s < q:
        raise ValueError('invalid component size, mark count or palette')
    if k == 0:
        v = count_component(m,(),q,s)
        return v,v,1,1
    small = (1,)*(k-1)+(m-k+1,)
    if m >= 2*k:
        large = (2,)*(k-1)+(m-2*k+2,)
        ways = m if m>2*k else m//k
    else:
        large = (1,)*(2*k-m)+(2,)*(m-k)
        ways = m*comb(k,m-k)//k
    return (count_component(m,small,q,s), count_component(m,large,q,s),
            m if m>k else 1,ways)


def total_extremes(n,k,q,s):
    if not 0 <= k <= n:
        raise ValueError('invalid number of restrictions')
    if n % 2:
        return extremes(n,k,q,s)
    m = n//2
    rows = []
    for j in range(max(0,k-m),min(m,k)+1):
        a,b,c,d = extremes(m,j,q,s)
        A,B,C,D = extremes(m,k-j,q,s)
        # If either factor must vanish, every pair yields zero. For a zero
        # minimum, take the union of pairs with at least one zero factor.
        left,right = comb(m,j),comb(m,k-j)
        lo_ways = c*C if a*A else left*right-(left-(c if a==0 else 0))*(right-(C if A==0 else 0))
        hi_ways = d*D if b*B else left*right
        rows.append((a*A,b*B,lo_ways,hi_ways))
    low = min(r[0] for r in rows)
    high = max(r[1] for r in rows)
    return (low,high,sum(c for a,b,c,d in rows if a==low),
            sum(d for a,b,c,d in rows if b==high))


def direct(n,q,s):
    """Independent enumeration using actual vertex sums, then a superset sum."""
    a = [0]*(1<<n)
    for w in product(range(1,q+1), repeat=n):
        sigma = [w[i-1]+w[i] for i in range(n)]
        if all(sigma[i-1]!=sigma[i] for i in range(n)):
            eligible = sum(1<<i for i,x in enumerate(w) if x<=s)
            a[eligible] += 1
    # A weighting with eligibility mask T counts for every subset of T.
    for i in range(n):
        bit = 1<<i
        for t in range(1<<n):
            if not t & bit:
                a[t] += a[t | bit]
    return a


def check_all():
    rows=[]
    for q,nmax in [(3,10),(4,8),(5,7),(6,6)]:
        for s in range(2,q):
            for n in range(3,nmax+1):
                counts = direct(n,q,s)
                cases = [Counter() for _ in range(n+1)]
                for mask,y in enumerate(counts):
                    v = formula(n,mask,q,s)
                    if v != y:
                        raise AssertionError((n,q,s,mask,v,y))
                    cases[mask.bit_count()][y] += 1
                for k,table in enumerate(cases):
                    got = (min(table),max(table),table[min(table)],table[max(table)])
                    predicted = total_extremes(n,k,q,s)
                    if got != predicted:
                        raise AssertionError((n,q,s,k,got,predicted))
                rows.append(dict(n=n,q=q,s=s,assignments=q**n,placements=1<<n,
                                 budgets=n+1,discrepancies=0))
    return dict(rows=rows,totals={k:sum(r[k] for r in rows)
                                for k in ('assignments','placements','budgets','discrepancies')})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',help='compare with archived exact enumeration')
    args=parser.parse_args()
    data=check_all()
    if args.check:
        ref=json.loads(Path(__file__).with_name('enumeration.json').read_text())
        if ref != data:
            raise SystemExit('archived counts differ')
        print('Verified',data['totals'])
    else:
        print(json.dumps(data,indent=2))
