"""Follow up the largest observed deviation from expected clean counts."""
from math import sqrt
from random import Random
from itertools import product
from fractions import Fraction as Q
from analysis import costs,read
from lab import ROOT,assignment
from design import draw,validate
from frontier import COLS
from paired import certify,canonical


def restriction():
    # No use of monotonic extension across disjoint dates.
    boxes=set()
    for row in product(range(4),repeat=4):
        if sum(v+2*(v>0) for v in row)<=11:
            boxes.add(row)
    pairs={canonical(tuple((a,b,0) for a,b in zip(x,y))) for x in boxes for y in boxes
           if all(a+b<=4 for a,b in zip(x,y))}
    value=certify(sorted(pairs),COLS,4)[0]
    print('Unpruned disjoint game',len(pairs),value)
    assert len(pairs)==283 and value==Q(1179,11168)


def diagnostic():
    probs=[float(costs('disjoint',x)) for x in COLS]
    p=[1.]+[0.]*260
    for r in probs:
        for _ in range(64):
            for i in range(260,0,-1):
                p[i]=p[i]*(1-r)+p[i-1]*r
            p[0]*=1-r
    mean=sum(probs)
    var=sum(x*(1-x) for x in probs)
    logged=sum(1 for _,m,_,_,_,u,v,t in read(ROOT/'observations') if m=='disjoint' and u+v==0)
    assert logged==260
    print('Initial disjoint, observed, mean, sd, tail >=260',logged,64*mean,
          sqrt(64*var),1-sum(p[:260]))
    # Chosen after the initial run. Repeat only the sampler and outcome comparison.
    rng=Random(4820159)
    runs=2000
    hits=0
    for x in COLS:
        a,b=assignment(x)
        for _ in range(runs):
            d,e=draw('disjoint',rng)
            validate('disjoint',(d,e))
            assert set(d).isdisjoint(e)
            hits+=int(a.isdisjoint(d) and b.isdisjoint(e))
    print('Follow-up campaigns, clean, expected clean, sd',len(COLS)*runs,hits,
          mean*runs,sqrt(var*runs))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    restriction()
    diagnostic()
