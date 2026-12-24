"""Rebuild every live prefix and independently enumerate compatible completions."""
from collections import Counter, defaultdict
import csv
from lift import reduced
from functools import lru_cache
from itertools import product
from pathlib import Path
from sys import argv
from model import (W,SEEDS,SCENES,CASES,CAP,R,FRAME,HEAD,ROLES,P,workload,schedule,
                   accept,policies,vector_sum,verdict)

ROOT=Path(__file__).resolve().parent
ALL=ROLES+('all_info',)
ROWS=[list(product(*(range(n+1) for n in cap))) for cap in CAP]


def encode(kind,row):
    a,b,c=row
    t=a+b+c
    if kind=='B':
        return t>>1,0,0
    if kind=='E':
        return t,0,0
    if kind=='C':
        return (t%4)*15+(a%5)*3+b%3,((t&3)<<5)|((a&7)<<2)|(b&3),0
    if kind=='F':
        return row
    raise ValueError('bad kind')


@lru_cache(None)
def brute(snapshot):
    candidates=[list(rows) for rows in ROWS]
    for (w,kind),obs in snapshot:
        candidates[w]=[x for x in candidates[w] if encode(kind,x)==obs]
    possible=set()
    least=999
    for matrix in product(*candidates):
        miss=sum(max(r-sum(col),0) for r,col in zip(R,zip(*matrix)))
        least=min(least,miss)
        possible.add('fail' if miss else 'pass')
    if not possible:
        return 'inconsistent',None
    return (P if len(possible)>1 else possible.pop()),least


def audit(seed,folder):
    confirm=seed==31109
    with (folder/f'events-{seed}.csv').open() as src:
        reader=csv.DictReader(src)
        assert reader.fieldnames==HEAD+(['lift','lift_deficit','extra_ns'] if confirm else [])
        entries=iter(reader)
        for n,(scene,case,rep) in enumerate(workload(seed)):
            expected=[schedule(seed,n,w,scene) for w in W]
            count=sum(map(len,expected))
            truth=verdict(vector_sum(CASES[case]))
            store={}
            first={k:None for k in ALL}
            at={k:None for k in ALL}
            elapsed=0
            calls=[]
            prefixes=0
            costs=[]
            marginal=[0,0]
            for j in range(count):
                row=next(entries)
                assert [int(row[k]) for k in ('seed','cohort','rep','step')]==[seed,n,rep,j]
                assert row['case']==case and row['scene']==scene
                w,kind=int(row['worker']),row['kind']
                assert expected[w].pop(0)==(int(row['due_us']),kind)
                data=tuple(int(row[k]) for k in 'abc')
                assert data==encode(kind,CASES[case][w])
                accept(store,w,kind,data)
                obs=policies(store)
                assert tuple(row[k] for k in ROLES)==obs[:-1] and int(row['deficit'])==obs[-1]
                tick=int(row['elapsed_ns'])
                cpu=int(row['compute_ns'])
                assert 0<cpu<=tick-elapsed and tick>=1000*int(row['due_us'])
                elapsed=tick
                calls.append(cpu)
                flow=brute(tuple(sorted((k,d) for k,d in store.items() if k[1]!='C')))
                assert flow==(row['flow'],obs[-1])
                key=tuple(sorted(store.items()))
                oracle,minimum=brute(key)
                assert (oracle,minimum)==reduced(store)
                if confirm:
                    assert row['lift']==oracle and int(row['lift_deficit'])==minimum
                    costs.append(int(row['extra_ns']))
                    assert 0<costs[-1]<=cpu
                for col in (0,1):
                    only=reduced(store,(col,))[0]
                    marginal[col]+=int(only==P and oracle!=P)
                    assert only==P or only==oracle
                assert oracle in (truth,P)
                row['all_info']=oracle
                for k in ALL:
                    assert row[k] in (truth,P)
                    if row[k]!=P:
                        assert row[k]==oracle
                        if first[k] is None:
                            first[k]=tick
                            at[k]=j+1
                    else:
                        assert first[k] is None
                prefixes+=int(oracle!=P and row['fused']==P)
            assert all(not x for x in expected)
            yield dict(seed=seed,n=n,scene=scene,case=case,truth=truth,first=first,at=at,
                       count=count,calls=calls,prefixes=prefixes,costs=costs,marginal=marginal)


def quant(vals,p=50):
    return sorted(vals)[(len(vals)*p+99)//100-1] if vals else None


def fmt(ns):
    return '-' if ns is None else f'{ns/1e6:.3f}'


def display(items):
    for name,block in [('all',items)]+[(s,[a for a in items if a['scene']==s]) for s in SCENES]:
        print(name,len(block),'reports',sum(a['count'] for a in block))
        print('policy   resolved pass fail  <=4ms <=8ms   p50,p95 ms   median packet')
        for k in ALL:
            times=[a['first'][k] for a in block if a['first'][k] is not None]
            ok=sum(a['first'][k]!=None and a['truth']=='pass' for a in block)
            packets=[a['at'][k] for a in block if a['at'][k] is not None]
            print(k,len(times),ok,len(times)-ok,*(sum(x<=t*1000000 for x in times) for t in (4,8)),
                  fmt(quant(times)),fmt(quant(times,95)),quant(packets))
    calls=[x for a in items for x in a['calls']]
    print('frames, bytes, collector p50/p95/max ns',len(calls),len(calls)*FRAME.size,
          *(quant(calls,p) for p in (50,95,100)))
    print('pending but decidable prefixes',sum(a['prefixes'] for a in items))
    print('resolved fused vs all-info first packet (< = > unresolved)',
          Counter('both pending' if a['at']['all_info'] is None else
                  'fused pending' if a['at']['fused'] is None else
                  'same' if a['at']['fused']==a['at']['all_info'] else 'later' for a in items))
    print('fused still pending',Counter((a['scene'],a['case']) for a in items if a['at']['fused'] is None))
    extras=[x for a in items for x in a['costs']]
    if extras:
        print('lift p50,p95,max ns',*(quant(extras,p) for p in (50,95,100)))
    print('decidable prefixes lost under each lone code',*(sum(a['marginal'][i] for a in items) for i in (0,1)))
    for seed in sorted({a['seed'] for a in items}):
        block=[a for a in items if a['seed']==seed]
        print('seed',seed,'resolved/median ms',[(k,sum(a['at'][k]!=None for a in block),
              fmt(quant([a['first'][k] for a in block if a['at'][k]!=None]))) for k in ALL])
    for name in ('ordered','reordered','no_exact','split','silent'):
        for role in ('flow','fused','all_info'):
            yes=Counter(a['case'] for a in items if a['scene']==name and a['at'][role]!=None)
            print(name,role,dict(yes))


def coverage():
    for w,rows in enumerate(ROWS):
        for col in (0,1):
            code={encode('C',x)[col] for x in rows}
            both={(encode('B',x)[0],encode('C',x)[col]) for x in rows}
            assert len(both)==len(rows)
            print('worker',w,'code',col,len(code),'with band',len(both))
    assert FRAME.size==7
    assert vector_sum(CAP)==(6,6,9)
    assert sum(sum(sum(x) for x in mat) for mat in CASES.values())>0
    for shape in product(*ROWS):
        status=verdict(vector_sum(shape))
        for kinds in ('BC','EC'):
            evidence={(w,k):encode(k,shape[w]) for w in W for k in kinds}
            assert policies(evidence)[4]==status
    store={}
    accept(store,0,'E',(3,0,0))
    accept(store,0,'E',(3,0,0))
    try:
        accept(store,0,'E',(4,0,0))
    except ValueError:
        assert store[0,'E']==(3,0,0)
    else:
        raise AssertionError('conflict accepted')
    accept(store,0,'B',(0,0,0))
    try:
        policies(store)
    except ValueError:
        pass
    else:
        raise AssertionError('incompatible total accepted')
    print('All 4,608 worker matrices, duplicate and two conflict checks passed.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    coverage()
    path=ROOT/argv[1] if len(argv)>1 else ROOT/'data'
    items=[a for seed in SEEDS for a in audit(seed,path)]
    print('current',sum(sum(sum(x) for x in CASES[a['case']]) for a in items))
    display(items)
    print('Confirmation')
    confirm=ROOT/argv[2] if len(argv)>2 else ROOT/'confirm'
    display(list(audit(31109,confirm)))
