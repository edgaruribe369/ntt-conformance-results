# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compute a separate minimax inspection for every fixed endpoint pair and count."""
import json
from pathlib import Path
from subprocess import run
from records import calendars, SOURCE


def encode(t,data,base,g,k,w,budget):
    a,v,p,f = data
    if (not 2<=len(t)<=20000 or not 2<=k<=10 or not 0<=budget<=12 or
        not 0<=base<=g or g<=0 or max(g,w)>10**9 or w<0 or
        not len(a)==len(v)==len(t) or max(map(abs,t))>10**15 or
        max(map(abs,a+v+[f]))*2+len(t)*abs(p)>=2**62):
        raise ValueError('record out of range')
    return ' '.join(map(str,[len(t),g,k,w,base,p,f,budget]))+'\n'+''.join(
        f'{x} {y} {z}\n' for x,y,z in zip(t,a,v))

def batch(binary,records):
    p = run([str(Path(binary).resolve())],input=''.join(records),
            capture_output=True,text=True,check=True)
    rows = [list(map(int,line.split())) for line in p.stdout.splitlines()]
    if len(rows)!=len(records):
        raise ArithmeticError('row count')
    return rows


def evaluate(binary,rates,archive,budget=3):
    table = {x['label']:x for x in json.loads((SOURCE/'results.json').read_text())}
    for label,t,data,base in calendars(rates,archive):
        x = table[label]
        out = []
        for row in x['rows']:
            if row['mixed']<=row['joint']:
                continue
            g,k,w = (row[q] for q in ['gap','k','width'])
            scores, = batch(binary,[encode(t,data,base,g,k,w,budget)])
            if scores[-1]>row['joint']:
                more, = batch(binary,[encode(t,data,base,g,k,w,12)])
                if scores!=more[:budget+1]:
                    raise ArithmeticError('budget stability')
                scores = more
            if (scores[0]!=row['mixed'] or scores[-1]<row['joint'] or
                len(scores) not in (budget+1,13) or scores!=sorted(scores,reverse=True)):
                raise ArithmeticError('score check')
            out.append(dict(gap=g,k=k,width=w,scores=scores,exact=row['joint']))
        yield dict(label=label,scale=x['scale'],cases=len(x['rows']),strict=out)


if __name__=='__main__':
    import sys
    print(json.dumps(list(evaluate(*sys.argv[1:])),separators=(',',':')).replace('},{','},\n{'))
