"""Recreate the three synthetic demand schedules and all candidate layouts."""
from itertools import accumulate
from random import Random
from planner import Model,plan,limit,profiles
import csv
from io import StringIO
from pathlib import Path

MODEL=Model(128,16,16,4096,16)
N,K,M,P,H=MODEL


def demand(seed,shift=False):
    rng=Random(seed)
    zones=((46,63),(101,107)) if shift else ((13,30),(81,87))
    for _ in range(1200):
        toss=rng.randrange(10)
        if toss<8:
            a,b=zones[toss>=5]
            x=rng.randrange(a,b)
            yield x,x+rng.choice((1,1,1,2,3))
        else:
            length=rng.choice((1,4,9,16,32))
            x=rng.randrange(N+1-length)
            yield x,x+length


TRACES={'fit':list(demand(23)),'repeat':list(demand(24)),
        'shift':list(demand(25,True))}
BUDGETS={'tight':14*P+16*H,'middle':18*P+9*H,
         'relaxed':22*P+9*H,'free':None}


def designs():
    out={'even8':(16,)*8,'even16':(8,)*16,'even32':(4,)*32}
    for name,b in BUDGETS.items():
        out[name]=plan(MODEL,TRACES['fit'],b)[1]
    return out


def metrics(layout,trace):
    cuts=list(accumulate(layout,initial=0))
    inputs=returned=opens=worst=0
    for a,b in trace:
        rw=0
        for x,y in zip(cuts,cuts[1:]):
            if x<b and y>a:
                rw+=P*(y-x)+H
                opens+=1
        inputs+=rw
        returned+=(b-a)*P
        worst=max(worst,rw-P*(b-a))
    return inputs,returned,opens,worst


def table():
    out=StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(['design','trace','requests','input_bytes','returned_bytes',
                     'opens','observed_max_extra','universal_max_extra','lengths'])
    for name,layout in designs().items():
        for tag,trace in TRACES.items():
            writer.writerow([name,tag,len(trace),*metrics(layout,trace),limit(layout,P,H),
                            ' '.join(map(str,layout))])
    return out.getvalue()


if __name__=='__main__':
    print(table(),end='')
    for name,b in BUDGETS.items():
        print(name,b,len(profiles(MODEL,b)))

