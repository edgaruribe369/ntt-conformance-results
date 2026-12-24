# SPDX-License-Identifier: MIT
"""Check the planner against dynamic programming and the two-file sensitivity result."""
from plan import Model
from itertools import combinations_with_replacement
from pathlib import Path
import json


def compare(m,cap,h=None,weights=None):
    path=m.greedy(cap,h)
    dp=m.optimum(cap,h,weights)
    assert (dp is None)==(path is None)
    if path:
        report=m.report(path)
        assert report['peak']<=cap
        w=weights or [1]*m.n
        assert dp[0]==sum(x*y for x,y in zip(w,reversed(report['files'])))
    return path


def check():
    records=json.loads((Path(__file__).parent/'measurements.json').read_text())
    assert len(records)==18
    for label,data in records.items():
        m=Model(**data['params'])
        for i,j,size,rows in data.get('edges',[])+data.get('staged',[])+data.get('chain',[])+([data['direct']] if 'direct' in data else []):
            assert m.cost(i,j)==size and rows==m.t+max(0,m.quota(j)-i)
        if 'edges' in data:
            assert len(data['edges'])==15
            for k,row in enumerate(data['frontier']):
                path=compare(m,m.base(m.n)+m.c*k)
                assert list(path)==row['path']
                assert m.report(path)['total']==row['total']
        else:
            cap=int(label.split('-')[1]) if label.startswith('boundary') else 512000
            path=compare(m,cap)
            assert list(path)==data['chosen']['path']
            assert m.report(path)['files']==[e[2] for e in data['staged']]
            assert m.report(path)['total']==data['chosen']['total']
    for policy in ('False','True','threshold'):
        delta=records['boundary-511719-'+policy]['chosen']['total']-records['boundary-511720-'+policy]['chosen']['total']
        assert delta==(156687 if policy=='threshold' else 9199)
    cases=jumps=0
    for n in range(1,7):
        for t in range(1,n+1):
            for floor in combinations_with_replacement(range(t+1),n+1):
                if any(u>j for j,u in enumerate(floor)):
                    continue
                m=Model(n,t,7,2*n,2,9,floor)
                assert m.greedy(m.cost(n-1,n)-1) is None
                for h in {1,n}:
                    for cap in {m.cost(n-1,n),m.base(n)+m.c*(t//2),m.cost(0,n)}:
                        compare(m,cap,h)
                        compare(m,cap,h,tuple(n**(n-j-1) for j in range(n)))
                        cases+=2
                if n==t:
                    continue
                for k in range(1,t):
                    cap=m.base(n)+m.c*(t-k)
                    first,second=compare(m,cap),compare(m,cap-1)
                    assert first==(0,k,n) and second==(0,k+1,n)
                    delta=m.report(second)['total']-m.report(first)['total']
                    assert delta==m.A-m.c+m.p*(m.quota(k+1)-m.quota(k))
                    upper=m.A-m.c+m.p*min(t,n-t+1)
                    assert delta<=upper
                    if k==t-1 and floor[t]==t and floor[t-1]==0:
                        assert delta==upper
                    jumps+=1
    print(cases,'weighted and unweighted planner comparisons;',jumps,'two-step changes')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
