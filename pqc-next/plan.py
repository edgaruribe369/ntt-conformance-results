# SPDX-License-Identifier: MIT
"""Offline single-log landmark planning. Integer arithmetic. No network access."""
from bisect import bisect_left, bisect_right
from collections import namedtuple
from itertools import accumulate

Edge = namedtuple("Edge", "src dst bound label")

def depth(s,e):
    """Exact maximum new-leaf proof depth under draft-09 two-subtree cover."""
    if not 0<=s<e: raise ValueError("invalid leaf interval")
    if e-s==1: return 0
    bit=(s^(e-1)).bit_length()-1
    mid=((e-1)>>bit)<<bit
    return (max(mid-s,e-mid)-1).bit_length()

def edges_for(batches, times, wait, cap, batch_cap, lifetime=None,exact_depth=None):
    """Each batch=(issue time,count,max expiry); unique increasing issue times.
    times: strictly increasing candidate allocation times, no allocation before first issue.
    lifetime optionally uses conservative expiration allocation_time+lifetime.
    None uses exact prefix maximum expiry of modeled entries, as allowed by MTC draft.
    """
    if not batches or not times or wait<0 or cap<0 or batch_cap<1:
        raise ValueError("empty or negative input")
    ages, counts, expiry = map(list, zip(*batches))
    if ages != sorted(set(ages)) or list(times)!=sorted(set(times)):
        raise ValueError("times must be unique and ordered")
    if min(counts)<1 or any(e<=a for a,e in zip(ages,expiry)):
        raise ValueError("invalid issuance or expiry")
    if times[0]<ages[0]:
        raise ValueError("allocations before first issue unavailable")
    if lifetime is not None and lifetime<max(e-a for a,e in zip(ages,expiry)):
        raise ValueError("lifetime too small")
    n=len(times)
    out=[]
    def put(i,j,b,label): out.append(Edge(i,j,b,label))
    def upper(l,r,k,label): # candidates l..r-1
        put(l,r,k,label)
    def lower(l,r,k,label):
        put(r,l,-k,label)
    for j in range(n):
        upper(j,j+1,1,"binary")
        lower(j,j+1,0,"binary")
    for a in ages:
        lower(bisect_left(times,a),bisect_right(times,a+wait),1,"wait")
    # Prefix count and latest notAfter. Tree size must increase every landmark.
    ct=list(accumulate(counts))
    pref=list(accumulate(expiry,max))
    idx=[bisect_right(ages,t)-1 for t in times]
    starts=[0]+[j for j in range(1,n) if idx[j]!=idx[j-1]]+[n]
    for l,r in zip(starts,starts[1:]):
        upper(l,r,1,"distinct tree size")
    expiry_at=[(t+lifetime if lifetime is not None else pref[i])
               for t,i in zip(times,idx)]
    # Simultaneous active count can only increase at a selected allocation time.
    # At candidate t, use all earlier candidates whose exact expiration exceeds t.
    for r,t in enumerate(times,1):
        l=min(r,bisect_right(expiry_at,t))
        upper(l,r,cap,"active state")
    # Break each potential B+1 consecutive leaves with a landmark after the
    # first and strictly before the last. It suffices to begin at each batch's first leaf.
    before=0
    for a,c in zip(ages,counts):
        j=bisect_right(ct,before+batch_cap)
        if j<len(ages):
            lower(bisect_left(times,a),bisect_left(times,ages[j]),1,"proof cap")
        before+=c
    if exact_depth is not None:
        if exact_depth<0: raise ValueError("negative depth")
        before=0
        for i,(a,c) in enumerate(zip(ages,counts)):
            lo,hi=i-1,len(ages)
            while hi-lo>1:
                j=(lo+hi)//2
                if depth(before,ct[j])>exact_depth: hi=j
                else: lo=j
            if hi<len(ages):
                lower(bisect_left(times,a),bisect_left(times,ages[hi]),1,"exact depth")
            before+=c
    return out

def shortest(n,edges):
    """Bellman-Ford from prefix vertex n, return potentials or cycle of edges."""
    d=[None]*n+[0]; pred=[None]*(n+1)
    for run in range(n+1):
        final=None
        for e in edges:
            v=d[e.src]
            if v is None: continue
            z=v+e.bound
            if d[e.dst] is None or z<d[e.dst]:
                d[e.dst]=z; pred[e.dst]=e; final=e.dst
        if final is None:
            if any(v is None for v in d):
                raise RuntimeError("binary back-edges missing")
            return [v-d[0] for v in d],None
    # One more round after n necessary rounds => negative cycle.
    # Chase n+1 predecessor edges to enter a cycle.
    cur=final
    for j in range(n+1):
        cur=pred[cur].src
    begin=cur; cycle=[]
    while True:
        e=pred[cur]; cycle.append(e); cur=e.src
        if cur==begin: break
    cycle.reverse()
    assert sum(e.bound for e in cycle)<0
    assert all(e.dst==f.src for e,f in zip(cycle,cycle[1:]+cycle[:1]))
    return None,cycle

def plan(batches,times,wait,cap,batch_cap,lifetime=None,exact_depth=None):
    edges=edges_for(batches,times,wait,cap,batch_cap,lifetime,exact_depth)
    y,cycle=shortest(len(times),edges)
    if y is None:
        return None,cycle
    assert y[0]==0
    assert all(y[e.dst]-y[e.src]<=e.bound for e in edges)
    assert all(y[j+1]-y[j] in (0,1) for j in range(len(times)))
    return [t for j,t in enumerate(times) if y[j+1]>y[j]],None

def replay(batches,alloc,wait,cap,batch_cap,lifetime=None,exact_depth=None):
    """Direct schedule evaluator, returns (valid,stats), independent of constraint graph."""
    p=0; pref=-10**100; active=[]; max_active=max_batch=max_wait=0
    total_h=0; total_n=0; valid=True; max_depth=0
    for t in alloc:
        left=p; left_index=total_n; count=0
        while p<len(batches) and batches[p][0]<=t:
            a,c,e=batches[p]; w=t-a
            pref=max(pref,e); count+=c; p+=1
            max_wait=max(max_wait,w); total_h+=c*w; total_n+=c
        if left==p: valid=False
        else: max_depth=max(max_depth,depth(left_index,total_n))
        active=[e for e in active if e>t]
        e=t+lifetime if lifetime is not None else pref
        if e>t: active.append(e)
        max_active=max(max_active,len(active)); max_batch=max(max_batch,count)
    valid=valid and p==len(batches) and max_active<=cap and max_batch<=batch_cap and max_wait<=wait
    valid=valid and (exact_depth is None or max_depth<=exact_depth)
    return valid,dict(depth=max_depth,landmarks=len(alloc),active=max_active,batch=max_batch,wait=max_wait,
                      mean_wait=round(total_h/total_n,6) if total_n else None)

def periodic(batches,times,wait,cap,batch_cap,period,phase,lifetime=None,exact_depth=None):
    """One update per fixed cadence; omit if tree size did not change."""
    alloc=[]; p=0
    ages=[a for a,c,e in batches]
    for t in times:
        if (t-phase)%period==0:
            pos=bisect_right(ages,t)
            if pos>p:
                alloc.append(t); p=pos
    ok,s=replay(batches,alloc,wait,cap,batch_cap,lifetime,exact_depth)
    return alloc,s,ok

def min_wait(batches,times,cap,batch_cap,max_wait,lifetime=None,exact_depth=None):
    """Feasibility is monotone in wait. Return tight wait and schedule."""
    lo,hi=-1,max_wait
    sol,_=plan(batches,times,hi,cap,batch_cap,lifetime,exact_depth)
    if sol is None: return None,None
    while hi-lo>1:
        m=(lo+hi)//2
        z,_=plan(batches,times,m,cap,batch_cap,lifetime,exact_depth)
        if z is None: lo=m
        else: hi=m; sol=z
    return hi,sol
