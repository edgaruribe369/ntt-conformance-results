# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Explain previously recorded strict comparisons using a minimal set of ranks."""
from pathlib import Path
import json
import sys
from solver import minimum, witness

SOURCE = Path(__file__).resolve().parents[1]/'disruption-windows'
sys.path.insert(0,str(SOURCE))
from study import read, instance, profiles, clocks, points
from envelope import pair_bounds


def calendars(rates,archive):
    for scheme in ['COW','T12']:
        for hold in ['earlier','later']:
            src = read(rates,scheme,hold)
            *_,ev = instance(*src,600,True)
            data = ([x.leaving for x in ev],[x.entering for x in ev],
                    ev[0].extra,max(x.alone for x in ev))
            yield scheme+'-'+hold, [x.start for x in ev], data, 600
    for label,ts,_ in clocks(archive):
        rates = (3567,5195) if label=='sweep' else (3468,5051)
        for (profile,(full,resumed,declined)),c in zip(profiles(),rates):
            cost,idx = [],[]
            for j,x in enumerate(ts):
                if j==0 or x>renewed+1000000:
                    renewed = x
                    cost.append(8000*full)
                else:
                    cost.append(8000*resumed)
                    idx.append(j)
            data,_,_ = points(cost,[c*t for t in ts],idx,8000*(declined-resumed),False)
            yield label+'-'+profile+'-'+str(c),[ts[j] for j in idx],data,0

def analyze(rates,archive):
    source = json.loads((SOURCE/'results.json').read_text())
    table = {x['label']:x for x in source}
    for label,t,data,base in calendars(rates,archive):
        x = table[label]
        if x['n']!=len(t) or x['single']!=data[-1] or x['base']!=base:
            raise ValueError('replay inputs')
        rows = []
        for row in x['rows']:
            if row['mixed']<=row['joint']:
                continue
            g,k,w = (row[q] for q in ['gap','k','width'])
            score,p,q = pair_bounds(t,*data,base,g,k,w,continuous=True)
            i,j,r = p[0],p[-1],len(p)
            if (i,j,r)!=(q[0],q[-1],len(q)) or score!=row['mixed']:
                raise ArithmeticError('reference discrepancy')
            args = t[i:j+1],r,g,k,w
            marks = minimum(*args,base)
            if not marks or witness(*args,marks,base) is not None:
                raise ArithmeticError('missing obstruction')
            if witness(*args,(),base) is None:
                raise ArithmeticError('not a strict witness')
            for a in range(len(marks)):
                if witness(*args,marks[:a]+marks[a+1:],base) is None:
                    raise ArithmeticError('redundant mark')
            d = r-1
            ceiling = 2*(d//(k+1))-int(d%(k+1)==0)
            if len(marks)>ceiling:
                raise ArithmeticError('theorem bound')
            rows.append(dict(gap=g,k=k,width=w,first=i,last=j,count=r,marks=marks,
                             ceiling=ceiling,relaxed=score,joint=row['joint']))
        print(label,len(rows),file=sys.stderr,flush=True)
        yield dict(label=label,scale=x['scale'],cases=len(x['rows']),strict=rows)


if __name__=='__main__':
    print(json.dumps(list(analyze(*sys.argv[1:])),separators=(',',':')).replace('},{','},\n{'))
