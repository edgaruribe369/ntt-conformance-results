"""Executable examples for the observation reconciler and the census policy."""
from pathlib import Path
from random import Random
from collections import Counter
import json
from design import adjudicate, draw, validate
import gate
from paired import canonical
from frontier import ROWS

ROOT=Path(__file__).resolve().parent


def main():
    days=draw('robust',Random(19))
    validate('robust',days)
    assert days==((0,4,5,9,11),(2,6,7,12,14))
    for outcome in ('clean','pending','detected','inconsistent'):
        events=json.loads((ROOT/'examples'/(outcome+'.json')).read_text())
        assert adjudicate(days,events)==outcome
        assert adjudicate(days,list(reversed(events))+events[:1])==outcome
        print(outcome,len(events),'events')
    assert adjudicate(days,[[0,0,'stale']])=='detected'
    # Check every subset of current events. Only full receipt allows clean.
    expected=[(d,i,'current') for d,row in enumerate(days) for i in row]
    for mask in range(1<<len(expected)):
        event=[v for j,v in enumerate(expected) if mask>>j&1]
        assert adjudicate(days,event)==('clean' if len(event)==len(expected) else 'pending')
    print('Verified',2**len(expected),'partial observation sets')
    tested=0
    for r in range(21):
        value,x,p,law=gate.optimize(r)
        used=Counter()
        for t in range(32):
            a,b=map(set,gate.draw(p,Random(100*r+t)))
            blocks=[set(range(4*i,4*i+4)) for i in range(4)]
            orbit=canonical(tuple((len(g&a),len(g&b),len(g&a&b)) for g in blocks))
            index=ROWS.index(orbit)
            assert index in p
            used[index]+=1
            tested+=1
        assert sum(used.values())==32
    print('Checked',tested,'issued schedules')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
