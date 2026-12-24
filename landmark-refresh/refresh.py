# SPDX-License-Identifier: MIT
"""Offline and causal planning of atomic, validated landmark-receipt slots.

Ticks are 0..T-1; release/deadline/last-retention are inclusive. The
program plans completed, verified receives, not cryptographic validation.
"""
from dataclasses import dataclass
from collections import Counter
import heapq

@dataclass(frozen=True)
class Receipt:
    release: int
    due: int
    keep: int


def validate(jobs, T):
    if T <= 0 or any(not (0 <= j.release <= j.due < T and j.due <= j.keep) for j in jobs):
        raise ValueError('bad inclusive receipt calendar')


def counts(jobs, T):
    validate(jobs,T)
    def prefix(values):
        histogram=Counter(values); s=0; out=[]
        for t in range(T):
            s+=histogram[t]; out.append(s)
        return out
    return prefix(j.release for j in jobs),prefix(j.due for j in jobs),prefix(j.keep+1 for j in jobs)


def agreeable_order(jobs):
    order=sorted(range(len(jobs)),key=lambda i:(jobs[i].release,jobs[i].due,i))
    if any(jobs[x].due>jobs[y].due for x,y in zip(order,order[1:])):
        raise ValueError('release and deadline orders disagree')
    return order


def audit(jobs,downloads,cap,mem):
    T=len(cap); validate(jobs,T)
    if len(downloads)!=T or len(mem)!=T or min(cap+mem)<0: return None
    seen=set(); resident=set(); sizes=[]
    due=[[] for _ in cap]; expired=[[] for _ in cap]
    for i,j in enumerate(jobs):
        due[j.due].append(i)
        if j.keep+1<T: expired[j.keep+1].append(i)
    for t,js in enumerate(downloads):
        for i in expired[t]:resident.discard(i)
        if len(js)>cap[t]: return None
        for i in js:
            if not 0<=i<len(jobs) or i in seen or not jobs[i].release<=t<=jobs[i].due: return None
            seen.add(i); resident.add(i)
        if len(resident)>mem[t]: return None
        if any(i not in resident for i in due[t]): return None
        sizes.append(len(resident))
    return sizes if len(seen)==len(jobs) else None


def latest(jobs,cap):
    """Pointwise-minimum cumulative downloads over all bandwidth-feasible plans."""
    T=len(cap);validate(jobs,T)
    if min(cap)<0: raise ValueError('negative service')
    bucket=[[] for _ in cap]
    for i,j in enumerate(jobs):bucket[j.due].append(i)
    p=[]; plan=[[] for _ in cap]
    for t in range(T-1,-1,-1):
        for i in bucket[t]:heapq.heappush(p,(-jobs[i].release,i))
        for _ in range(min(cap[t],len(p))):
            r,i=heapq.heappop(p)
            if -r>t:return None
            plan[t].append(i)
        if p and -p[0][0]>=t:return None
    return plan if not p else None


def viability(R,D,E,mem,automaton):
    """General finite-state capacity automaton, deterministic calendar.

    automaton[t][q] = list of (capacity, next_state) events; capacity is
    observed before choosing transfers. All states in each stage supplied.
    Return sets of admissible pre-tick cumulative counts, each an interval
    or None, including terminal states derived from the last transitions.
    """
    T=len(R); n=D[-1]
    if not (len(D)==len(E)==len(mem)==len(automaton)==T) or T<1:
        raise ValueError('invalid lengths')
    if min(mem)<0: raise ValueError('negative memory')
    U=[min(r,m+e) for r,m,e in zip(R,mem,E)]
    v=[{} for _ in range(T+1)]
    for events in automaton[-1].values():
        for c,q in events:v[T][q]=(n,n)
    for t in range(T-1,-1,-1):
        for q,events in automaton[t].items():
            if not events:raise ValueError('empty event list')
            lower,upper=0,n
            for c,qn in events:
                if c<0:raise ValueError('negative service')
                tail=v[t+1][qn]
                if tail is None: lower,upper=1,0;break
                a=max(D[t],tail[0]);b=min(U[t],tail[1])
                if a>b:lower,upper=1,0;break
                lower=max(lower,a-c);upper=min(upper,b)
            v[t][q]=(lower,upper) if lower<=upper else None
    return v


def blackout(cap,f):
    if f<0 or min(cap)<0:raise ValueError('negative budget')
    # State = remaining number of blackout ticks, including current tick.
    return [{q:([(c,q),(0,q-1)] if q else [(c,q)]) for q in range(f+1)} for c in cap]


def replay(jobs,cap,mem,f,failures,table=None):
    T=len(cap);R,D,E=counts(jobs,T);order=agreeable_order(jobs)
    if len(set(failures))>f or any(t<0 or t>=T for t in failures):raise ValueError('outside outage envelope')
    auto=blackout(cap,f)
    v=table if table is not None else viability(R,D,E,mem,auto)
    if v[0][f] is None or not v[0][f][0]<=0<=v[0][f][1]:return None
    x=0;q=f;plan=[];effective=[]
    for t,c in enumerate(cap):
        if t in failures:q-=1;c=0
        tail=v[t+1][q];assert tail is not None
        y=max(x,D[t],tail[0]);assert y<=min(R[t],mem[t]+E[t],tail[1],x+c)
        plan.append(order[x:y]);x=y;effective.append(c)
    sizes=audit(jobs,plan,effective,mem);assert sizes is not None
    return plan,sizes


def worst_certificate(R,D,E,cap,f):
    """Exact minimum constant memory for <=f full blackout slots (fixed cap).

    Robust scalar lower requirements. State with q=f still possible at any
    t along all-good history. Floor for that state is the worst future suffix
    acquisition need. Feasibility and peak memory are obtained in O(T f).
    Returns memory and one interval witness (a,b, lost_ticks) if feasible,
    or an independent bandwidth infeasibility interval with release cap.
    """
    T=len(cap);n=D[-1]
    # P[t][q] = maximum deficit of deadlines in [t,T] over suffix intervals
    # beginning at t and <=q failures within them. B indexes maximizing ends.
    P=[[0]*(f+1) for _ in range(T+1)];B=[[T-1]*(f+1) for _ in range(T+1)]
    for t in range(T-1,-1,-1):
        for q in range(f+1):
            # After current event must cover D[t] or tail deficit.
            s_good=max(D[t],P[t+1][q])-cap[t]
            b_good=t if D[t]>=P[t+1][q] else B[t+1][q]
            best=max(0,s_good);end=b_good
            if q:
                s_bad=max(D[t],P[t+1][q-1]);b_bad=t if D[t]>=P[t+1][q-1] else B[t+1][q-1]
                if s_bad>best:best,end=s_bad,b_bad
            P[t][q]=best;B[t][q]=end
    def witness(a,b):
        # Earliest failing interval starts after a, ends at b inclusive.
        lost=sorted(sorted(range(a+1,b+1),key=lambda k:(-cap[k],k))[:f])
        return a,b,lost
    if P[0][f]>0:return None,witness(-1,B[0][f])
    bound=0;key=(0,0,[])
    for t in range(T):
        x=max(D[t],P[t+1][f]);b=t if D[t]>=P[t+1][f] else B[t+1][f]
        if x>R[t]:return None,witness(t,b)
        if x-E[t]>bound: bound=x-E[t];key=witness(t,b)
    return bound,key


def check_interval(R,D,E,cap,f,mem,witness):
    a,b,lost=witness;T=len(cap)
    if not -1<=a<=b<T or len(set(lost))!=len(lost) or len(lost)>f or any(not a<t<=b for t in lost):return False
    supply=sum(cap[t] for t in range(a+1,b+1) if t not in lost)
    upper=0 if a<0 else (R[a] if mem is None else min(R[a],mem+E[a]))
    return D[b]>upper+supply


def eager(jobs,cap):
    """Exact earliest prefix accumulation on a known capacity path."""
    R,D,E=counts(jobs,len(cap));agreeable_order(jobs);x=0;resident=[]
    for r,d,e,c in zip(R,D,E,cap):
        x=min(r,x+c)
        if x<d:return None
        resident.append(x-e)
    return resident
