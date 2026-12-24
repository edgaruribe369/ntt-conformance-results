"""Check local evidence, finite optimizers, sharp summary bounds and tables."""
import argparse
import csv
from collections import Counter
from itertools import product
from io import StringIO
import json
from pathlib import Path
import random

from fixtures import N,QUOTA,model,schedule,large
from quota import solve,radii
from summary_bound import report,bound,saturate

ROOT=Path(__file__).resolve().parent


def evidence(folder):
    with (folder/'observations.csv').open(newline='') as f:
        data=csv.reader(f)
        assert next(data)==['change','slot','group','principal','epoch','stamp','py_ok','node_ok']
        rows=[list(map(int,row)) for row in data]
    models=[]
    epochs=Counter()
    for c in range(N):
        cases=[]
        for j,(g,i,e,t) in enumerate(schedule(c)):
            record=rows[c*20+j]
            assert record==[c,j,g,i,e,t,1,1]
            epochs[e]+=1
            cases.append(record[2:6])
        models.append(model(cases))
    assert len(rows)==20*N
    print('Checked both APIs on the saved outcome rows',len(rows),'by epoch',dict(epochs))
    return models


def count(case,ys):
    return {i for g,i,t,a,b in case['receipts'] if a<=t+ys[g]<b}


def witness(case,r,w):
    x=w['anchor']
    ys=w['offsets']
    assert case['anchor'][0]<=x<=case['anchor'][1]
    assert len(case['domains'])==len(ys)
    assert all(a<=y<=b and abs(y-x)<=r for y,(a,b) in zip(ys,case['domains']))
    labels=count(case,ys)
    assert sorted(labels)==w['identities'] and len(labels)==w['count']


def oracle(case,limit):
    # Pointwise enumeration. No segmentation, subset transforms or interval bound.
    A,B=case['anchor']
    buckets=[set() for _ in range(limit+1)]
    for ys in product(*(range(a,b+1) for a,b in case['domains'])):
        first=min(max(abs(y-x) for y in ys) for x in range(A,B+1))
        if first<=limit:
            buckets[first].add(len(count(case,ys)))
    result=[]
    feasible=set()
    for group in buckets:
        feasible.update(group)
        result.append((min(feasible),max(feasible)) if feasible else None)
    return result


def agreement(case,r,q,z,pair):
    if pair is None:
        assert z=={'status':'inconsistent'}
        return
    assert (z['minimum']['count'],z['maximum']['count'])==pair
    assert z['status']==('guaranteed' if pair[0]>=q else 'impossible' if pair[1]<q else 'unresolved')
    for tag in ('minimum','maximum'):
        witness(case,r,z[tag])


def varied():
    rng=random.Random(22026)
    inconsistent=0
    def span():
        return sorted(rng.choices(range(-2,4),k=2))
    for _ in range(300):
        m=rng.randint(1,4)
        q=rng.randint(1,7)
        rows=[]
        for _ in range(rng.randrange(16)):
            i,j=span()
            rows.append([rng.randrange(m),rng.randrange(6),rng.randrange(-2,3),i,j+1])
        case=dict(anchor=span(),domains=[span() for _ in range(m)],receipts=rows)
        ys=[rng.randint(a,b) for a,b in case['domains']]
        reference=oracle(case,5)
        changes=set(radii(case))
        for r,p in enumerate(reference):
            z=solve(case,r,q)
            agreement(case,r,q,z,p)
            if (r==0 or p!=reference[r-1]) and p is not None:
                assert r in changes
            if p is None:
                inconsistent+=1
        for wide in [False,True]:
            small=report(case,ys,wide)
            ref=oracle(saturate(small),5)
            for r,p in enumerate(ref):
                u=bound(small,r)
                if p is None:
                    assert u is None and reference[r] is None
                else:
                    assert reference[r][0]<=u==p[0]
    print('Checked 300 varied models at six radii, including',inconsistent,'infeasible cases')
    for c in [dict(anchor=[1,0],domains=[[0,2]],receipts=[]),
              dict(anchor=[0,0],domains=[[0,2]],receipts=[[1,2,3,4,5]]),
              dict(anchor=[0,0],domains=[[0,2]],receipts=[[0,2,3,5,5]])]:
        try:
            solve(c,0,1)
        except ValueError:
            continue
        raise AssertionError('bad model accepted')
    big=large()
    assert radii(big)==[0,1]
    for r,p in [(0,(64,64)),(1,(48,76)),(10**12,(48,76))]:
        agreement(big,r,60,solve(big,r,60),p)
    print('Large-domain fixture checked at three radii')


def replay(models,build):
    def save(name,s):
        p=ROOT/name
        if build:
            p.write_text(s)
        assert p.read_text()==s
    stream=StringIO()
    wr=csv.writer(stream,lineterminator='\n')
    wr.writerow(['change','radius','minimum','maximum','status','point_bound','interval_bound'])
    info=[Counter() for _ in range(5)]
    histogram=Counter()
    thresholds=Counter()
    choices=[]
    baseline=Counter()
    for c,case in enumerate(models):
        q=QUOTA
        reference=oracle(case,4)
        zs=[solve(case,r,q) for r in range(5)]
        ys=zs[-1]['minimum']['offsets']
        point,wide=(report(case,ys,b) for b in (False,True))
        for r,(pair,z,d) in enumerate(zip(reference,zs,info)):
            agreement(case,r,q,z,pair)
            L,U=pair
            for t in range(6,13):
                thresholds[t,r,'guaranteed']+=int(L>=t)
                thresholds[t,r,'impossible']+=int(U<t)
            v,w=bound(point,r),bound(wide,r)
            assert L<=w<=v<=len(point[3])
            wr.writerow([c,r,L,U,z['status'],v,w])
            d.update([z['status']])
            d.update(dict(L=L,U=U,point_exact=int(v==L),wide_exact=int(w==L),
                          point_below=int(v<q),wide_below=int(w<q)))
        nominal=count(case,[0]*4)
        per_group=set()
        for g in range(4):
            per_group.update(set.intersection(*[
                {i for a,i,t,l,h in case['receipts'] if a==g and l<=t+y<h}
                for y in range(-4,5)]))
        baseline['nominal']+=int(len(nominal)>=q)
        baseline['fixed_names']+=int(len(per_group)>=q)
        baseline['fixed_sum']+=len(per_group)
        baseline['unknown_at_nominal_pass']+=int(len(nominal)>=q and reference[0][0]<q)
        assert len(per_group)<=reference[-1][0]
        histogram[reference[0][0]-reference[-1][0]]+=1
        if reference[1][0]>=q and reference[2][0]<q:
            choices.append(c)
    save('results.csv',stream.getvalue())
    selected=choices[0]
    save('example.json',json.dumps(models[selected],indent=2)+'\n')
    print('Selected example',selected)
    for r,d in enumerate(info):
        print(r,dict(d))
    sensitivity=StringIO()
    tab=csv.writer(sensitivity,lineterminator='\n')
    tab.writerow(['quota','radius','guaranteed','impossible','unresolved'])
    for q in range(6,13):
        for r in range(5):
            yes=thresholds[q,r,'guaranteed']
            no=thresholds[q,r,'impossible']
            tab.writerow([q,r,yes,no,N-yes-no])
    save('thresholds.csv',sensitivity.getvalue())
    print('Lower count gap',dict(sorted(histogram.items())))
    print('Baselines',dict(baseline))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--build',action='store_true',help='regenerate derived results and example')
    cli.add_argument('--evidence',type=Path,default=ROOT/'evidence')
    args=cli.parse_args()
    cases=evidence(args.evidence)
    replay(cases,args.build)
    varied()
    print('Paper 22 checks passed')

