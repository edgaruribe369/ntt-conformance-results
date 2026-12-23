# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Aggregate archive selection on local, historical membership events. No network."""
from bisect import bisect_right
from datetime import datetime, timedelta
from itertools import combinations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
START, END = datetime(2019,1,1), datetime(2026,12,22)
NAMES = ('certifi','node','pip')

def require(ok):
    if not ok:
        raise ValueError('inconsistent replay')

def mask(keys):
    return sum(1<<k for k in set(keys))

def states(d,names=NAMES,stop=END):
    t=[START]
    x=[tuple(mask(d['initial'][s]) for s in names)]
    for date,s,added,removed in d['events']:
        dt=datetime.strptime(date,'%Y-%m-%dT%H:%M:%SZ')
        if dt>=stop or s not in names:
            continue
        require(dt>t[-1])
        i=names.index(s)
        y=list(x[-1])
        add,rm=mask(added),mask(removed)
        require(not (add & y[i]) and y[i]&rm==rm and add&rm==0)
        y[i]^=add|rm
        t.append(dt)
        x.append(tuple(y))
    return t,x

def gap(a,b):
    changes=[i^j for i,j in zip(a,b)]
    union=0
    for u in changes:
        union |= u
    return (sum(v.bit_count() for v in changes),
            union.bit_count(),sum((u^v).bit_count() for u,v in combinations(changes,2)))

def stats(x,indices):
    return [sum(vals) for vals in zip(*(gap(x[i],x[j]) for i,j in zip(indices,indices[1:])))]

def calendar(t,months=1,day=1,offset=0,stop=END):
    cuts=[0]
    m=offset
    while True:
        z=datetime(2019+m//12,1+m%12,day)
        if z>=stop:
            break
        if z>START:
            cuts.append(bisect_right(t,z)-1)
        m+=months
    return cuts+[len(t)-1]

def greedy(x,individual=False):
    """Store last full state before a second flip of a tracked identity."""
    selected=[0]
    seen=set()
    last={}
    bound=[]
    for i,(a,b) in enumerate(zip(x,x[1:]),1):
        keys=set()
        for s,(u,v) in enumerate(zip(a,b)):
            z=u^v
            while z:
                k=(z&-z).bit_length()-1
                keys.add((s,k) if individual else k)
                z&=z-1
        if seen&keys:
            w=min(seen&keys)
            selected.append(i-1)
            bound.append([last[w],i-1,list(w) if individual else w])
            seen.clear()
        seen.update(keys)
        for k in keys:
            last[k]=i
    selected.append(len(x)-1)
    require(all(a<=b for a,b,_ in bound))
    require(all(e[1]<f[0] for e,f in zip(bound,bound[1:])))
    return selected,bound

def dp(x,strict=True,sign=1):
    """Exact best (sign=1) or worst (-1) pair transitions at every archive size."""
    n=len(x)
    cost=[[gap(x[i],x[j]) for j in range(n)] for i in range(n)]
    prefix=[0]
    for i in range(n-1):
        prefix.append(prefix[-1]+cost[i][i+1][0])
    opts={0:(0,[0])}
    result={}
    for k in range(2,n+1):
        new={}
        for j in range(k-1,n):
            best=-10**12
            for i,(value,path) in opts.items():
                if i>=j:
                    continue
                if strict and cost[i][j][0]!=prefix[j]-prefix[i]:
                    continue
                v=value+sign*cost[i][j][2]
                if v>best:
                    new[j]=(v,path+[j])
                    best=v
        opts=new
        if n-1 in opts:
            value,path=opts[n-1]
            require(value*sign==stats(x,path)[2])
            result[k]=[value*sign,path]
    return result

def basic(t,x,stop=END):
    out={'states':len(t),'full':stats(x,range(len(t)))}
    for label,months in [('month',1),('quarter',3),('year',12),('ends',999)]:
        p=calendar(t,months,stop=stop)
        out[label]=[len(p),len(set(p)),*stats(x,p)]
    for label,individual in [('bits',True),('vectors',False)]:
        y,bound=greedy(x,individual)
        out[label]=[len(y),*stats(x,y)]
        k=0 if individual else 1
        require(out[label][k+1]==out['full'][k])
    return out

def duration(t,x):
    # Complete pair disagreements only. Exclude left- and right-censored runs.
    visits={name:[] for name in ('month','quarter')}
    for name,freq in [('month',1),('quarter',3)]:
        visits[name]=[datetime(y,m,1) for y in range(2019,2027)
                      for m in range(1,13,freq)]
    records=[]
    left=right=spans=0
    windows=[]
    for i,j in combinations(range(len(x[0])),2):
        for k in range(max(max(row).bit_length() for row in x)):
            z=[((row[i]^row[j])>>k)&1 for row in x]
            left+=z[0]
            right+=z[-1]
            spans+=int(all(z))
            start=None
            for pos in range(1,len(z)):
                if z[pos]>z[pos-1]:
                    start=t[pos]
                    first=pos
                if z[pos]<z[pos-1] and start is not None:
                    end=t[pos]
                    windows.append((first,pos-1,int((end-start).total_seconds())))
                    records.append((int((end-start).total_seconds()),
                                    {f:any(start<=d<end for d in days)
                                     for f,days in visits.items()}))
                    start=None
    require(2*len(records)+left+right-2*spans==stats(x,range(len(x)))[2])
    result={'left':left,'right':right,'spanning':spans}
    for days in (0,1,7,30,90):
        group=[(seconds,hit) for seconds,hit in records if seconds>=days*86400]
        summary={'count':len(group),'seconds':sum(z for z,_ in group)}
        for f in visits:
            missed=[z for z,h in group if not h[f]]
            summary[f+'_missed']=[len(missed),sum(missed)]
        windows_at_least=sorted([(a,b) for a,b,z in windows if z>=days*86400],
                                key=lambda x:(x[1],x[0]))
        selected=[]
        packing=[]
        for a,b in windows_at_least:
            if not selected or a>selected[-1]:
                selected.append(b)
                packing.append([a,b])
        require(all(any(a<=i<=b for i in selected) for a,b in windows_at_least))
        require(all(u[1]<v[0] for u,v in zip(packing,packing[1:])))
        summary['interior']=selected
        summary['disjoint']=packing
        result[str(days)]=summary
    return result

def run(d):
    t,x=states(d)
    out=basic(t,x)
    out['episodes']=duration(t,x)
    for label,mode in [('single',True),('joint',False)]:
        sel,w=greedy(x,mode)
        out[label+'_indices']=sel
        out[label+'_lower_bound']=w
    best=dp(x)
    worst=dp(x,sign=-1)
    free=dp(x,False)
    out['frontier_columns']=['snapshots','min_pair_given_bits','max_pair_given_bits','max_pair']
    out['frontier']=[[i,worst.get(i,[None])[0],best.get(i,[None])[0],free[i][0]] for i in free]
    out['witnesses']={'best_min_bits':best[min(best)][1],
                      'worst_min_bits':worst[min(best)][1],
                      'best_33_bits':best[33][1],'best_33':free[33][1]}
    require(min(best)==out['bits'][0])
    require(min(k for k in free if free[k][0]==out['full'][2])==out['vectors'][0])
    for label,months in [('month',1),('quarter',3)]:
        scores=[stats(x,calendar(t,months,day,offset))[2]
                for offset in range(months) for day in range(1,29)]
        out[label+'_phase']=[len(scores),min(scores),max(scores)]
    out['one_source']={s:basic(*states(d,(s,)))['full'][0] for s in NAMES}
    out['two_source']={a+'_'+b:basic(*states(d,(a,b))) for a,b in combinations(NAMES,2)}
    for label,step in [('utc_day',1),('week_from_start',7)]:
        bins={}
        for i,z in enumerate(t[1:],1):
            bins[(z-START).days//step]=i
        sub=[0]+list(bins.values())
        subtime=[START]+[min(END,START+timedelta(days=step*(i+1)))-timedelta(seconds=1)
                         for i in bins]
        out[label]=basic(subtime,[x[i] for i in sub])
    for start,stop,label in [(START,datetime(2026,10,1),'before_october'),
                             (datetime(2026,10,1),datetime(2026,11,1),'october')]:
        lo=bisect_right(t,start)-1
        hi=bisect_right(t,stop)
        block=x[lo:hi]
        out[label]={'full':stats(block,range(len(block))),'ends':list(gap(block[0],block[-1]))}
        if start==START:
            out[label]['quarter']=stats(block,calendar(t[:hi],3,stop=stop))
    return out

if __name__=='__main__':
    data=json.loads((HERE/'history.json').read_text())
    findings={f:run(d) for f,d in data.items()}
    print(json.dumps(findings,indent=1))
