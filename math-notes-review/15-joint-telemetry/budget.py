"""Minimax admission check using recorded timing scales. Python 3.11+."""
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import argparse
import csv
import io
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'11-critical-checkpoints'))
from checkpoint import solve   # earlier deterministic solver, no random delays


def convolve(a,b):
    out=Counter()
    for x,xcount in a.items():
        for y,ycount in b.items():
            out[x+y]+=xcount*ycount
    return out


def summed(law,h):
    out=Counter({0:1})
    for _ in range(h):
        out=convolve(out,law)
    return out


def probability(law,s):
    return Q(sum(v for k,v in law.items() if k<=s),sum(law.values()))


def quantile(law,target):
    total=sum(law.values())
    v=0
    for t in sorted(law):
        v+=law[t]
        if v>=total*target:
            return t
    raise ValueError(target)


def direct_game(n,h,b,c,law):
    """Alternative solver. Decide within a segment, before each compute slot.
    Interrupt before the outcome of the chosen slot or allow it to finish.
    Failing consumes the exposed slot, then an iid delay from law.
    'left' counts write slots for which an attempt has already been spent.
    """
    mass=sum(law.values())
    @lru_cache(None)
    def V(i,f,q,time,volatile=0,left=0):
        if not i:
            return Q(1)
        if time < i-volatile+left:
            return Q(0)
        if left:
            success=(V(i-volatile,f,q,time-1) if left==1 else
                     V(i,f,q,time-1,volatile,left-1))
        else:
            success=Q(1) if volatile+1==i else V(i,f,q,time-1,volatile+1)
        value=success
        if f:
            failure=sum(w*V(i,f-1,q,time-1-r) for r,w in law.items())/mass
            value=min(success,failure)
        if not left and volatile and q:
            value=max(value,V(i,f,q-1,time,volatile,c))
        return value
    return lambda s:V(n,h,b,n+s)


def tests():
    checked=0
    for law in [{0:1,2:3},{1:2,2:1,4:2},{0:1,1:1,3:1}]:
        for n,h,b,c in product(range(1,7),range(4),range(4),(1,2)):
            w=solve(n,c,h,b,0)[0]
            game=direct_game(n,h,b,c,law)
            bound=summed(law,h)
            for s in range(max(0,w-1),w+h*max(law)+2):
                p=probability(bound,s-w)
                assert game(s)==p,(law,n,h,b,c,s,game(s),p)
                checked+=1
    print(checked,'deadline values checked against slot play')


def empirical():
    with (HERE/'observations.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if int(r['pass'])>=4]
    keys=['lookup_ns','unwrap_ns','read_ns','open_ns']
    data=[tuple(map(int,[r[k] for k in keys])) for r in rows]
    slot=25000
    yield 'joined',Counter((sum(x)+slot-1)//slot for x in data)
    for label,field in [('none',None),('bytes','bytes'),('image','image')]:
        buckets=defaultdict(list)
        for r,x in zip(rows,data):
            buckets[r[field] if field else None].append((sum(x[:2]),sum(x[2:])))
        lower=Counter()
        for sample in buckets.values():
            a,y=map(sorted,zip(*sample))
            prev=0
            for t in range((a[-1]+y[-1]+slot-1)//slot+1):
                # Min on-time count. Any pairing includes at least
                # #(X<=x)+#(Y<=t-x)-m successful pairs.
                cur=max(0,max(i+1+bisect_right(y,t*slot-x)-len(a) for i,x in enumerate(a)))
                if cur>prev:
                    lower[t]+=cur-prev
                assert cur>=prev
                prev=cur
            assert prev==len(a)
        assert sum(lower.values())==len(rows)
        yield label,lower


def scenarios():
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow('report h attempts replay q90 q95 q99 reserve95 reserve99'.split())
    for label,law in empirical():
        for h in (1,2,3,4):
            total=summed(law,h)
            qs=[quantile(total,Q(p,100)) for p in [90,95,99]]
            for b in (4,8,12):
                w=solve(400,4,h,b,0)[0]
                out.writerow([label,h,b,w,*qs,w+qs[1],w+qs[2]])
    return buf.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    tests()
    path=HERE/'admission.csv'
    data=scenarios().encode()
    if args.write:
        path.write_bytes(data)
    else:
        assert data==path.read_bytes()
    print('48 conditional service comparisons OK')
