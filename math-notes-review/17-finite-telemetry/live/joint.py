"""Exact counts of reachable (total, supplement) pairs. Python 3.11+.

This audit enumerates ordered witness families directly, checks two-order
coefficient identities using independent integer convolution, and checks
the equal-width and all two-class optima on complete finite boxes.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

from audit_total import vectors, verdict


def coefficients(lengths):
    """Multiply the interval polynomials with the indicated positive lengths."""
    poly=[1]
    for length in lengths:
        assert length>0
        out=[0]*(len(poly)+length-1)
        for t,n in enumerate(poly):
            for i in range(length):
                out[t+i]+=n
        poly=out
    return poly


def witness_counts(box,r,s,order):
    """Count legal points having no early failure and later large coordinate."""
    counts=Counter()
    for x in box:
        for k,i in enumerate(order):
            if x[i]<r[i]:
                if all(x[j]<s[j] for j in order[k+1:]):
                    counts[sum(x)]+=1
                break
        else:
            counts[sum(x)]+=1
    return counts


def test_joint():
    specs=[(u,q) for u in range(1,4) for q in range(1,u+1)]
    cases=orders=identities=equal=0
    for d in range(1,5):
        for spec in combinations_with_replacement(specs,d):
            L,r=zip(*spec)
            s=tuple(u-q+1 for u,q in spec)
            box=list(vectors(L))
            P=prod(s)
            D=P+sum(q*(P//n) for q,n in zip(r,s))
            profiles={pi:witness_counts(box,r,s,pi) for pi in permutations(range(d))}
            orders+=len(profiles)
            assert all(sum(v.values())==D for v in profiles.values())
            bound=sum(max(v[t] for v in profiles.values()) for t in range(sum(L)+1))
            assert bound>=D
            assert (bound==D)==(len(set(s))==1)
            if len(set(s))==1:
                # Recompute the cardinality and decision directly.
                states={}
                for x in box:
                    label=(sum(x),tuple(z%s[0] for z in x[:-1]))
                    ok=verdict(x,r)
                    assert states.setdefault(label,ok)==ok
                assert len(states)==D
                equal+=1
            for pi,A in profiles.items():
                if d==1:
                    continue
                i,j,*rest=pi
                if s[i]==s[j]:
                    assert A==profiles[(j,i,*rest)]
                    continue
                if s[i]>s[j]:
                    continue
                B=profiles[(j,i,*rest)]
                peak=coefficients([r[i],r[j],s[j]-s[i]]+[s[t] for t in rest])
                # A-B=(1-z) z^s_i times the product above.
                expected=[0]*s[i]+peak+[0]*(sum(L)+1-s[i]-len(peak))
                assert len(expected)==sum(L)+1
                value=0
                for t in range(sum(L)+1):
                    value+=A[t]-B[t]
                    assert value==expected[t]
                assert bound>=D+max(peak)
                identities+=1
            cases+=1
    print("Cases up to permutation",cases,"equal slack",equal,
          "ordered families",orders,"unequal adjacent comparisons",identities)


def test_two():
    specs=[(u,q) for u in range(1,9) for q in range(1,u+1)]
    cases=maps=checks=0
    for a,b in product(specs,repeat=2):
        # Normalize so s[0]>=s[1].
        L,r=zip(*sorted((a,b),key=lambda z:z[0]-z[1],reverse=True))
        s,t=(u-q+1 for u,q in zip(L,r))
        D=s*t+r[0]*t+r[1]*s
        target=prod(u+1 for u in L)-r[0]*max(0,L[1]+1-s)
        assert target==D+r[0]*min(r[1],s-t)
        successes=[]
        box=list(vectors(L))
        for m in range(1,min(L)+2):
            # Equal-total labels depend only on the order of g1-g2.
            # All larger orders give distinct labels on every slice.
            states={}
            ok=True
            for x in box:
                label=(sum(x),x[0]%m)
                outcome=verdict(x,r)
                if states.setdefault(label,outcome)!=outcome:
                    ok=False
                checks+=1
            if ok:
                successes.append((m,len(states)))
            maps+=1
        assert successes[0][0]==min(s,L[1]+1)
        assert successes[0][1]==min(n for _,n in successes)==target
        cases+=1
    print("Ordered pairs",cases,"orders",maps,"point comparisons",checks)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_joint()
    test_two()

