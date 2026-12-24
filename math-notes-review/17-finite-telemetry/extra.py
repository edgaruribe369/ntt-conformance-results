"""Small independent arithmetic and finite-window exhibits. Standard library only."""
from itertools import combinations,product
from fractions import Fraction
from math import comb,lcm,prod
from collections import Counter
from check_transfer import last_factor
from finite import report,candidates,reduce_cells,expand,cumulative,read,profiles,WIDTHS,ROOT,SOURCE


def denom(u):
    return lcm(*(Fraction(prod(x-v for v in u if v!=t),prod(t-v for v in u if v!=t)).denominator
                 for t in u for x in range(len(u))))


def val(x,p):
    assert x
    n=0
    while x%p==0:
        n+=1
        x//=p
    return n


def balanced(u,p):
    power=p
    while True:
        bins=Counter(x%power for x in u)
        if max(bins.values())-(min(bins.values()) if len(bins)==power else 0)>1:
            return False
        if power>=len(u):
            return True
        power*=p


def premium():
    hist=Counter()
    for u in combinations(range(36),3):
        s=last_factor(u)
        assert s==denom(u)
        hist[val(s,2)]+=1
        for p in (2,3,5,7):
            assert balanced(u,p)==(s%p!=0)
    assert [hist[i] for i in range(10)]==[2916,1440,720,1080,432,356,124,60,8,4]
    print(sum(hist.values()),"omission designs verified")
    tests=0
    for k,r in product(range(4),(1,2)):
        for u in combinations(range(k+r),k):
            s=denom(u)
            B=[[(-1)**(t-j)*comb(k,t-j) if j<=t else 0 for j in range(r)]
               for t in range(k+r) if t not in u]
            for a,b,p in product((1,2,3),(1,2,3),(2,3)):
                for w in (1,2):
                    target=p**w
                    bound=0 if b%target==0 else w-val(b,p)+val(a*s,p)
                    for h in range(4):
                        mod=p**h
                        def hidden(v):
                            return all(a*sum(x*y for x,y in zip(v,row))%mod==0 for row in B)
                        fails=any(hidden(v) and any(b*x%target for x in v)
                                  for v in product(range(max(mod,target)),repeat=r))
                        assert fails==(h<bound)
                        tests+=1
    print(tests,"unequal-width checks")


def fiber(data):
    sums=report(data)
    base,rest,need=reduce_cells(candidates(sums),sums)
    return [{**base,**x} for x in expand(rest,need)]


def coarsen(data):
    out=Counter()
    for x,n in data.items():
        out[tuple(a//2 for a in x)]+=n
    return out


def nested():
    points=[(0,0,0),(1,2,2),(2,1,3),(3,3,1)]
    comparisons=0
    for L in range(1,65):
        fine=dict.fromkeys(points,L)
        coarse=coarsen(fine)
        assert fiber(fine)==[fine]
        tables=fiber(coarse)
        expected=[(a,3*L-2*a,3*L+a) for a in range(L+1)]
        assert sorted(cumulative(z,3) for z in tables)==expected
        reverse={**coarse,(2,2,2):1}
        assert len(fiber(reverse))==L+1
        assert fiber(coarsen(reverse))==[coarsen(reverse)]
        for cut in range(1,L+1):
            for j in range(3):
                def separates(h):
                    codes=[row[j]%(1<<h) for row in expected]
                    return set(codes[:cut]).isdisjoint(codes[cut:])
                assert next(h for h in range(L.bit_length()+2) if separates(h))==L.bit_length()+(j==1)
                comparisons+=1
    print(comparisons,"threshold widths, both coarsening directions")


def decisions():
    for j in range(6):
        rows=read(SOURCE if j==0 else ROOT/f"run{j}.csv")
        for w in WIDTHS:
            table=Counter(tuple(v//w for v in x) for x in rows)
            M=sum(map(max,zip(*table)))
            m=report(table)
            curves=profiles(m,M)[-1]
            qs={next((t for t,v in enumerate(c) if v>=1824),M) for c in curves}
            assert len(qs)==1
            assert 10+2*M<12+10*len(table)<18+8*len(m)
            if (j,w)==(3,5000):
                z=[c[17] for c in curves]
                assert (min(z),max(z),qs)==(851,865,{100})
                assert cumulative(table,M)[17]==862
    print("84 percentile and storage comparisons")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    premium()
    nested()
    decisions()
