"""Retrospective schedule comparison from paired failure totals, with optional overlap bit.

Input JSON contains before and after counts in the SAME archive order, and optionally
persistent (boolean, whether any failed identity is common to the dates). Example:
python3 -B diagnose.py examples/totals.json
All counts refer to the full snapshots. Never substitute the observed drill counts.
"""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from paired import canonical, compact

ROOT=Path(__file__).resolve().parent
# archive count -> archive size, failure count, payoff file and strategy names
CONFIG={4:(4,3,'curves.csv','fixed','fresh'),10:(8,5,'large.csv','coordinated','independent')}


def tables(m):
    n,k,file,c,f=CONFIG[m]
    out={}
    with (ROOT/file).open() as src:
        for row in csv.DictReader(src):
            x=tuple(tuple(map(int,t)) for t in row['history'].split())
            if x!=canonical(x) or x in out:
                raise ValueError('invalid payoff file')
            out[x]=Q(row[c]),Q(row[f])
    return out


def fields(report):
    if not isinstance(report,dict) or set(report) not in (
            {'before','after'},{'before','after','persistent'}):
        raise ValueError('use before, after and optional persistent')
    a,b=report['before'],report['after']
    if type(a)!=list or type(b)!=list or len(a)!=len(b) or len(a) not in CONFIG:
        raise ValueError('need aligned lists of 4 or 10 archive totals')
    n,k,*_=CONFIG[len(a)]
    if any(type(z)!=int or not 0<=z<=n for z in a+b) or sum(a)!=k or sum(b)!=k:
        raise ValueError(f'require exactly {k} failures per date')
    if 'persistent' in report and type(report['persistent'])!=bool:
        raise ValueError('persistent must be true or false if known')
    return n,a,b,report.get('persistent')


def possibilities(report):
    n,a,b,bit=fields(report)
    shapes=[[(u,v,h) for h in range(max(0,u+v-n),min(u,v)+1)]
            for u,v in zip(a,b)]
    ok={canonical(x) for x in product(*shapes)
        if bit is None or any(h for u,v,h in x)==bit}
    if not ok:
        raise ValueError('overlap bit contradicts the totals')
    return ok


def classify(values):
    if max(values)<0:
        return 'coordinated lower'
    if min(values)>0:
        return 'independent lower'
    return 'undetermined'


def diagnose(report):
    candidates=possibilities(report)
    lookup=tables(len(report['before']))
    ranking=sorted((lookup[x][0]-lookup[x][1],x) for x in candidates)
    def show(item):
        gap,x=item
        return dict(history=compact(x),coordinated=str(lookup[x][0]),
                    independent=str(lookup[x][1]),gap=str(gap),gap_per_million=float(10**6*gap))
    return dict(classes=len(candidates),comparison=classify([z for z,x in ranking]),
                lowest_difference=show(ranking[0]),highest_difference=show(ranking[-1]))


def verify():
    for m,expected in [(4,[(18,2,11),(30,0,5),(40,0,3)]),
                       (10,[(192,157,164),(354,0,114),(560,0,135)])]:
        lookup=tables(m)
        groups=[defaultdict(list) for _ in range(3)]
        strict=[]
        for x,(p,q) in lookup.items():
            a,b,h=map(list,zip(*x))
            totals=min(tuple(sorted(zip(a,b))),tuple(sorted(zip(b,a))))
            assert p!=q
            if sum(h):
                strict.append(p-q)
                assert p<q
            for g,key in zip(groups,(None,any(h),sum(h))):
                g[totals,key].append(x)
        assert len(strict)=={4:27,10:528}[m]
        zero=[p-q for x,(p,q) in lookup.items() if not sum(t[2] for t in x)]
        assert (sum(z<0 for z in zero),sum(z>0 for z in zero))=={4:(10,6),10:(5,185)}[m]
        print(m,'archives, persistent histories',len(strict),'largest gap',max(strict))
        for j,(g,expected_row) in enumerate(zip(groups,expected)):
            ambiguous=variable=0
            for (totals,extra),xs in g.items():
                if j!=2:
                    a,b=map(list,zip(*totals))
                    report=dict(before=a,after=b)
                    if j:
                        report['persistent']=extra
                    assert possibilities(report)==set(xs)
                gaps={lookup[x][0]-lookup[x][1] for x in xs}
                ambiguous+=min(gaps)<0<max(gaps)
                variable+=len(gaps)>1
            print('groups / conflicting rankings / unequal gaps',len(g),ambiguous,variable)
            assert (len(g),ambiguous,variable)==expected_row
    ex=json.loads((ROOT/'examples'/'totals.json').read_text())
    assert diagnose(ex)['comparison']=='undetermined'
    for bit,order in [(True,'coordinated lower'),(False,'independent lower')]:
        assert diagnose(dict(ex,persistent=bit))['comparison']==order
    for bad in [dict(ex,persistent=1),dict(ex,after=[5]),dict(ex,unexpected=2),
                dict(before=[3,0,0,0],after=[3,0,0,0],persistent=False),
                dict(before=[0,0,0,1],after=[1,2,0,0])]:
        try:
            diagnose(bad)
        except ValueError:
            continue
        raise AssertionError('accepted invalid report')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',nargs='?',type=Path)
    args=parser.parse_args()
    if args.file:
        print(json.dumps(diagnose(json.loads(args.file.read_text())),indent=2))
    else:
        verify()
