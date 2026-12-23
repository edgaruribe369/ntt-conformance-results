# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exact checks for three binary releases. Standard library only.

Run python3 -B check.py | cmp - check-results.json next to triple.py.
Bit 1 means low. A labels are the set bits of a three-bit mask.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
import json
from random import Random
from triple import plan, release


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def allocation(live, total, j):
    """Count assignments of total low bits with j in designated live slots."""
    return F(choose(live, j)*choose(3, total-j), comb(live+3, total))


def selected(a, I, J):
    """Obtain input and output count laws by counting subsets of slots."""
    b = 3-a
    xy = list(product(range(a+1), range(b+1)))
    x = {(r,s):allocation(a,I,r)*allocation(b,J,s) for r,s in xy}
    # Project totals to three designated positions per group. The remaining
    # a and b positions complete each group. Form the target without using
    # the implementation's hypergeometric and distribution helpers.
    h = [F(0)]*4
    for i,j in product(range(4),repeat=2):
        w = F(comb(3,i)*choose(a,I-i)*comb(3,j)*choose(b,J-j),
              comb(3+a,I)*comb(3+b,J))
        if i==j==1:
            h[0] += w*F(2,9)
            h[1] += w*F(7,9)
        elif i==j==2:
            h[0] += w*F(2,36)
            h[1] += w*F(9,36)
            h[2] += w*F(25,36)
        else:
            h[min(i,j)] += w
    y = {(r,s): h[r+s]*F(comb(a,r)*comb(b,s),comb(3,r+s)) for r,s in xy}
    check(sum(x.values())==sum(y.values())==1,"count mass")
    return x,y


def plans():
    ntables = nrows = 0
    slacks = {(u,v):[] for u in (1,2,3) for v in range(min(u,2)+1)}
    for a in range(4):
        for I,J in product(range(4+a),range(7-a)):
            x,y = selected(a,I,J)
            rows = plan(a,I,J)
            check(set(rows)=={k for k in x if x[k]},"coverage")
            out = dict.fromkeys(y,F(0))
            for (r,s),row in rows.items():
                check(sum(row.values())==1 and min(row.values())>=0,"row law")
                for (i,j),w in row.items():
                    check((i,j) in y and (not w or (i<=r and j<=s)),"downward support")
                    out[i,j] += w*x[r,s]
            check(out==y,"transport target")
            ntables += 1
            nrows += len(rows)
            if a==2 and I>=1 and J>=1:
                for event,values in slacks.items():
                    gap = sum(x[r,s]-y[r,s] for r,s in x if r>=event[s])
                    check(gap>=0,"upper-set slack")
                    values.append(gap)
    check(ntables==116 and len(slacks)==8 and
          all(len(row)==20 for row in slacks.values()),"table counts")
    return dict(plans=ntables,positive_input_rows=nrows,upper_set_tests=160,
                slacks=[dict(u=u,v=v,minimum=str(min(w)),maximum=str(max(w)),
                             tight=w.count(0)) for (u,v),w in slacks.items()])


def bits(x):
    return tuple((x>>j)&1 for j in range(3))


def counts(mask, a_mask):
    return (mask & a_mask).bit_count(), (mask & ~a_mask).bit_count()


def sublaw(label,r,s,x):
    """Expand a count policy into probabilities of the eight ordered masks."""
    i,j = counts(x,label)
    table = plan(label.bit_count(),r+i,s+j)[i,j]
    out = {}
    for y in range(8):
        if y & ~x:
            continue
        u,v = counts(y,label)
        prob = table[u,v]/(comb(i,u)*comb(j,v))
        if prob:
            out[y] = prob
    check(min(out.values())>0 and sum(out.values())==1,"ordered mask law")
    return out


def expanded(i,j,l,m):
    """Ordinary monomial coefficients of p^i q^j (1-p)^l (1-q)^m."""
    return {(i+u,j+v):(-1)**(u+v)*comb(l,u)*comb(m,v)
            for u,v in product(range(l+1),range(m+1))}


def add(dest,src,weight):
    for index,v in src.items():
        dest[index] += weight*v


def clean(d):
    return {ij:v for ij,v in d.items() if v}


def ordered():
    attempted = supported = 0
    common = None
    for label in range(8):
        a = label.bit_count()
        laws = [Counter() for _ in range(8)]
        for r,s,x in product(range(4),range(4),range(8)):
            row = sublaw(label,r,s,x)
            attempted += 1
            supported += len(row)
            i,j = counts(x,label)
            prob = expanded(r+i,s+j,3+a-r-i,6-a-s-j)
            for y,v in row.items():
                add(laws[y],prob,v*comb(3,r)*comb(3,s))
        laws = list(map(clean,laws))
        if common is None:
            common = laws
        check(laws==common,"ordered output differs across labels")
    mass,value = Counter(),Counter()
    for y,row in enumerate(common):
        add(mass,row,1)
        add(value,row,y.bit_count())
        check(row==common[(1<<y.bit_count())-1],"exchangeability")
    check(clean(mass)=={(0,0):1},"normalization")
    # A distinct opposite-group reference per slot gives 3pq.
    # The gain is pq(1-p)(1-q)(4-p-q+3pq/4).
    target = Counter({(1,1):3})
    for i,j,v in [(1,1,4),(2,1,-1),(1,2,-1),(2,2,F(3,4))]:
        add(target,expanded(i,j,1,1),v)
    check(clean(value)==clean(target),"utility polynomial")
    # Last factor = 11/4 + (1-p)/4 + (1-q)/4 + 3(1-p)(1-q)/4.
    # In particular the gain is positive throughout the open unit square.
    midpoint = sum(v*F(1,2)**(i+j) for (i,j),v in value.items())
    check(midpoint==F(243,256),"midpoint")
    return dict(conditional_states=attempted,positive_mask_actions=supported,
                ordered_mask_polynomials=64,exchangeable=True,
                midpoint_baseline="3/4",midpoint_utility=str(midpoint),
                midpoint_gain=str(midpoint-F(3,4)),
                low_count_coefficients=[[i,j,str(v)] for (i,j),v in sorted(clean(value).items())])


def exercise():
    """One seeded execution per labeled reference and live bit assignment."""
    rng=Random(20261222)
    calls=0
    for lab,x,r,s in product(range(8),repeat=4):
        labels = tuple('A' if v else 'B' for v in bits(lab))
        y=release(labels,bits(x),bits(r),bits(s),rng=rng)
        check(len(y)==3 and all(z in (0,1) for z in y),"sampler format")
        mask=sum(z<<i for i,z in enumerate(y))
        check(not mask & ~x and mask in sublaw(lab,r.bit_count(),s.bit_count(),x),
              "sampled action outside legal support")
        calls+=1
    return calls


if __name__=="__main__":
    print(json.dumps(dict(**plans(),**ordered(),seeded_calls=exercise()),indent=2))
