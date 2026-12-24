# SPDX-License-Identifier: MIT
"""Deterministic offline workload models using published issuer marginals."""
from pathlib import Path
from csv import DictReader, DictWriter
from random import Random
from statistics import mean
from fractions import Fraction
import json
from signals import (CA,Group,Landmark,active,caps,candidates,eligibility,
                     evaluate,hierarchy,members,optimize,signal_cost,standalone,walk)

ROOT=Path(__file__).parent
SEEDS=range(24)
MODES=("coherent","independent","branch","isolated")
BUDGETS=(10,20,30,40,64,96)


def input_weights():
    out={}
    with open(ROOT/'data/ca_weights.csv',newline='') as f:
        for r in DictReader(f):
            out.setdefault(r['source'],[]).append(int(r['weight']))
    return out


def split_weight(total, shape):
    den=sum(shape)
    d=[divmod(total*v,den) for v in shape]
    out=[q for q,r in d]
    need=total-sum(out)
    for i in sorted(range(len(out)),key=lambda i:(-d[i][1],i))[:need]:
        out[i]+=1
    assert sum(out)==total
    return out


def scenario(weights,seed,mode,now=None,shuffled=False):
    """Synthetic hierarchy and receipt snapshot with exact source CA mix.

    No issuer identity is used in routing or availability assumptions.
    All per-CA totals are source weight*1000; weights are distributed among
    currently active landmark cohorts using a deterministic age profile.
    """
    rng=Random(20261224000+seed)
    n=len(weights)
    now=16400+seed%24 if now is None else now
    stale_branch=rng.randrange(2)
    isolated=rng.randrange(n)
    cas=[]
    for i,w in enumerate(weights):
        duration=(2,3,4,6)[i%4]
        phase=rng.randrange(duration)
        life=(36,42,48,60)[i%4]
        starts=[t for t in range(now-life+1,now+1) if t%duration==phase]
        ages=[now-t for t in starts]
        shape=[1+((3*a+i+seed)%13) for a in ages]
        vals=split_weight(w*1000,shape)
        if mode=="coherent":
            lag=0; gap=0
        elif mode=="independent":
            lag=rng.randint(12,42) if rng.random()<.28 else rng.randint(0,6)
            gap=.012
        elif mode=="branch":
            half=int(i>=n//2)
            lag=rng.randint(18,36) if half==stale_branch else rng.randint(0,3)
            gap=.004
        elif mode=="isolated":
            lag=rng.randint(42,58) if i==isolated else rng.randint(0,2)
            gap=0
        else:
            raise ValueError(mode)
        complete=now-lag
        lms=tuple(Landmark(t,t+life,v,t<=complete and rng.random()>=gap)
                  for t,v in zip(starts,vals))
        cas.append(CA(f"cohort-{i+1}",complete,lms))
    if shuffled:
        rng.shuffle(cas)
    return hierarchy(cas),now


def greedy(root,now,budget):
    cutoff=caps(root,now)
    groups={g.name:g for g in walk(root)}
    opts={g.name:candidates(g,cutoff[g.name]) for g in groups.values()}
    group_members={name:tuple(ca.name for ca in members(g)) for name,g in groups.items()}
    cas=members(root)
    rec={ca.name:active(ca,now) for ca in cas}
    times={-1}|{t for ts in opts.values() for t in ts}
    reward={(name,t):sum(lm.weight for lm in records if lm.activation<=t)
            for name,records in rec.items() for t in times}
    costs={(name,t):signal_cost(groups[name],t) for name,ts in opts.items() for t in ts}
    fallback=len(standalone(root))
    selected={}
    expanded={ca.name:-1 for ca in cas}
    used=0
    current=0
    current_cost=fallback
    if current_cost>budget:
        return None
    while True:
        best=None
        for name,ts in opts.items():
            for t in ts:
                old=selected.get(name,-1)
                if t<=old:
                    continue
                new_used=used+costs[name,t]-(0 if old<0 else costs[name,old])
                prefix_count=sum(v<0 for v in expanded.values())
                gain=0
                for ca in group_members[name]:
                    before=expanded[ca]
                    if before<t:
                        gain+=reward[ca,t]-reward[ca,before]
                    if before<0:
                        prefix_count-=1
                nc=new_used+fallback*int(prefix_count>0)
                if gain<=0 or nc>budget:
                    continue
                key=(Fraction(gain,max(1,nc-current_cost)),gain,-nc,name,t)
                if best is None or key>best[0]:
                    best=(key,name,t,gain,new_used,nc)
        if best is None:
            result=evaluate(root,now,tuple(sorted(selected.items())))
            assert result[:2]==(current,current_cost)
            return current,current_cost
        _,name,t,gain,used,current_cost=best
        selected[name]=t
        current+=gain
        for ca in group_members[name]:
            expanded[ca]=max(expanded[ca],t)


def rows():
    for source,weights in input_weights().items():
        for mode in MODES:
            for seed in SEEDS:
                for shuffled in (False,True) if mode=="branch" else (False,):
                    root,now=scenario(weights,seed,mode,shuffled=shuffled)
                    denom=sum(lm.weight for ca in members(root) for lm in active(ca,now))
                    target=eligibility(root,now)
                    opts=optimize(root,now,max(BUDGETS))
                    leaf_names={g.name for g in walk(root) if g.ca}
                    shallow=optimize(root,now,max(BUDGETS),leaf_names|{root.name})
                    root_only=optimize(root,now,max(BUDGETS),{root.name})
                    leaves=optimize(root,now,max(BUDGETS),leaf_names)
                    assert opts[max(BUDGETS)][0]<=target
                    for b in BUDGETS:
                        g=greedy(root,now,b)
                        opt=opts[b]
                        ov,oc,sel,base=opt
                        assert evaluate(root,now,sel,base)[:2]==opt[:2]
                        vals=dict(root=root_only[b][0],leaves=leaves[b][0],
                                  shallow=shallow[b][0],greedy=g[0],optimal=ov)
                        assert ov==max(vals.values())
                        yield dict(source=source,mode=mode,seed=seed,
                                   shuffled=int(shuffled),budget=b,full_weight=denom,
                                   eligible_weight=target,**vals,bytes_used=oc,
                                   chosen_groups=len(sel),baseline=int(base))


def adversarial_family(k=64):
    # All IDs have equal prefix lengths using synthetic two-byte arcs.
    from itertools import count
    ids=count(1000)
    fresh=[CA(f'f{i}',1,(Landmark(1,3,1,True),)) for i in range(k)]
    stale=[CA(f's{i}',0,(Landmark(1,3,1,False),)) for i in range(k)]
    def node(rows):
        j=next(ids);p=(32473,11,j,1);name=f'g{j}'
        if len(rows)==1: return Group(name,p,ca=rows[0])
        m=len(rows)//2
        return Group(name,p,(node(rows[:m]),node(rows[m:])))
    root=node(fresh+stale)
    fallback=len(standalone(root));cost=fallback+1
    b=fallback+cost
    leaf_names={g.name for g in walk(root) if g.ca}
    opt=optimize(root,1,b)[b]
    shallow=optimize(root,1,b,leaf_names|{root.name})[b]
    assert opt[0]==k and shallow[0]==1
    return dict(cas=2*k,budget=b,optimal=opt[0],root_plus_leaves=shallow[0],
                selected=opt[2],baseline=opt[3])


def summarize(rs):
    print('workload rows',len(rs),'families',
          len({(r["source"],r["mode"],r["seed"],r["shuffled"]) for r in rs}))
    for mode in MODES:
        print('mode',mode)
        for b in BUDGETS:
            z=[r for r in rs if r['mode']==mode and r['budget']==b and not r['shuffled']]
            def share(method):
                return mean(r[method]/r['full_weight']*100 for r in z)
            print('budget',b,'n',len(z),'eligible mean',round(share('eligible_weight'),3),
                  *[f'{m} mean={share(m):.3f}' for m in ('root','leaves','shallow','greedy','optimal')],
                  'mean used',round(mean(r['bytes_used'] for r in z),3),
                  'opt>shallow',sum(r['optimal']>r['shallow'] for r in z),
                  'opt>greedy',sum(r['optimal']>r['greedy'] for r in z))
    for source in input_weights():
        z=[r for r in rs if r['source']==source and r['mode']=='branch' and r['budget']==30 and not r['shuffled']]
        def share(method): return mean(r[method]/r['full_weight']*100 for r in z)
        print('branch 30 bytes source',source,
              *[f'{m}={share(m):.3f}' for m in ('eligible_weight','root','leaves','shallow','greedy','optimal')])
    for shuf in (0,1):
        z=[r for r in rs if r['mode']=='branch' and r['budget']==30 and r['shuffled']==shuf]
        print('branch 30 bytes shuffled',shuf,'opt>shallow',sum(r['optimal']>r['shallow'] for r in z),
              'mean optimal',round(mean(r['optimal']/r['full_weight']*100 for r in z),3),
              'mean shallow',round(mean(r['shallow']/r['full_weight']*100 for r in z),3))
    print('constructed branch family',json.dumps(adversarial_family(),sort_keys=True))
    z=[r for r in rs if r['mode']!='coherent' and r['budget']==30 and not r['shuffled']]
    best=max(z,key=lambda r:(r['optimal']-r['shallow'])/r['full_weight'])
    print('example strongest gain at budget 30',json.dumps(best,sort_keys=True))
    root,now=scenario(input_weights()[best['source']],best['seed'],best['mode'])
    f=optimize(root,now,96);w=f[30]
    value,c,expanded,vec=evaluate(root,now,w[2],w[3])
    witness=dict(source=best['source'],mode=best['mode'],seed=best['seed'],
                 now=now,budget=30,weight=value,payload_bytes=c,selection=w[2],
                 standalone=w[3],expanded=expanded,vector_hex=vec.hex(),safe_caps=caps(root,now),
                 frontier=[(b,x[0],x[1]) for b,x in f.items()])
    (ROOT/'witness.json').write_text(json.dumps(witness,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    data=list(rows())
    with open(ROOT/'results.csv','w',newline='') as f:
        w=DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)
    summarize(data)
