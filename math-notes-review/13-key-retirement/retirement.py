"""Integer scheduling for an archive. No keys, cryptographic calls or cloud access."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations


@dataclass(frozen=True)
class Plan:
    moves: tuple
    critical: tuple
    cuts: tuple

    @property
    def total(self):
        return sum(self.moves)


def validate(cap,L,f,w=0):
    if (not cap or any(type(i)!=int or i<0 for i in (*cap,L,f,w)) or L<1):
        raise ValueError("Use nonnegative integers, a positive interval and a nonempty horizon")


def guarantee(cap,L,f):
    """Largest cohort, and first minimizing window (one-based).
    None means that there is no deadline within the horizon.
    """
    validate(cap,L,f)
    return min(((sum(sorted(cap[i:i+L],reverse=True)[f:]),i+1)
                for i in range(len(cap)-L+1)),default=(None,None))


def outage_sets(cap,f):
    live=[t for t,c in enumerate(cap,1) if c]
    for k in range(min(f,len(live))+1):
        yield from combinations(live,k)


def schedule(cap,L,N,f=0,w=0,outages=()):
    """Realize one path of the optimal causal rule. Positions start at 1.
    Only information up to t+w enters the choice for day t.
    """
    validate(cap,L,f,w)
    if type(N)!=int or N<=0:
        raise ValueError("cohort must be positive")
    T=len(cap)
    loss=set(outages)
    if len(loss)>f or any(type(t)!=int or not 1<=t<=T or cap[t-1]==0 for t in loss):
        raise ValueError("invalid outage history")
    limit,start=guarantee(cap,L,f)
    if limit is not None and N>limit:
        raise ValueError(f"infeasible at window {start}, supports {limit}")
    A=[0]
    cuts=[0]
    for t in range(1,T+1):
        observed=min(t+w,T)
        unspent=f-sum(i<=observed for i in loss)
        best,cut=A[-1],0
        known=0
        future=[]
        for e in range(t,min(T,t+L-1)+1):
            if e>t:
                if e<=observed:
                    known+=cap[e-1]*(e not in loss)
                else:
                    future.append(cap[e-1])
            if e<L:
                continue
            # The still unknown suffix can lose its largest unspent slots.
            floor=known+sum(sorted(future,reverse=True)[unspent:])
            need=A[e-L]+N-floor
            if need>best:
                best,cut=need,e
        assert 0<=best-A[-1]<=min(N,cap[t-1]*(t not in loss))
        A.append(best)
        cuts.append(cut)
    critical=[]
    t=T
    while t:
        if cuts[t]==0:
            t-=1
        else:
            start=cuts[t]-L+1
            critical.append((start,t,A[t]-A[start-1]))
            t=start-1
    assert sum(g for a,b,g in critical)==A[-1]
    return Plan(tuple(y-x for x,y in zip(A,A[1:])),tuple(reversed(critical)),tuple(cuts[1:]))


def verify(moves,cap,L,N,outages=()):
    """Check the aggregate certificate without enumerating the objects."""
    outages=frozenset(outages)
    return (len(moves)==len(cap)
            and all(type(q)==int and 0<=q<=min(N,c*(t not in outages))
                    for t,(q,c) in enumerate(zip(moves,cap),1))
            and all(sum(moves[t:t+L])>=N for t in range(len(moves)-L+1)))


def batches(moves,N):
    """Cyclic index allocation. A half-open range may wrap at N."""
    cursor=0
    for q in moves:
        if not 0<=q<=N:
            raise ValueError("invalid daily volume")
        yield (cursor,q)
        cursor=(cursor+q)%N


def uniform(T,L,N,c,f):
    """Clean oracle, worst full-information work and worst zero-preview work."""
    validate((c,),L,f)
    if type(T)!=int or T<=0 or type(N)!=int or N<=0:
        raise ValueError("expected positive T and N")
    if T<L:
        return 0,0,0
    p=L-f
    if N>c*p:
        raise ValueError("insufficient rolling capacity")
    k,r=divmod(T,L)
    m,s=divmod(T-f,p)
    return (k*N+max(0,N-c*(L-r)),k*N+max(0,N-c*max(0,p-r)),
            m*N+max(0,N-c*(p-s)))


def preview_rate(L,N,c,f,w):
    from fractions import Fraction as Q
    if min(c,N,L)<=0 or f<0 or w<0 or N>c*(L-f):
        raise ValueError("invalid rate parameters")
    return max(Q(N,L),Q(N-w*c,L-f-w) if w<L-f else 0)


def worst(cap,L,N,f,w):
    """Exact maximum and one attaining history. Complexity exponential in preview.
    States store used outages and the next w already disclosed outage bits.
    The code is for modest w or modest f, even on long calendars.
    """
    validate(cap,L,f,w)
    T=len(cap)
    if type(N)!=int or N<=0:
        raise ValueError("expected positive cohort")
    if T<L:
        return 0,()
    limit,start=guarantee(cap,L,f)
    if N>limit:
        raise ValueError(f"infeasible at window {start}, supports {limit}")
    w=min(w,L-1)
    if not w or not f:
        return schedule(cap,L,N,f).total,()
    # For ties choose the lexicographically smaller tuple of lost slots.
    def retain(table,key,value,loss):
        old=table.get(key)
        if old is None or value>old[0] or (value==old[0] and loss<old[1]):
            table[key]=(value,loss)

    def advance(states,t):
        day=t+w
        nxt={}
        for (z,mask),(value,loss) in states.items():
            shifted=mask>>1
            retain(nxt,(z,shifted),value,loss)
            if day<=T and cap[day-1] and z<f:
                retain(nxt,(z+1,shifted|(1<<(w-1))),value,loss+(day,))
        return nxt

    @lru_cache(None)
    def residual(t,e,z,mask):
        known=sum(cap[i-1] for i in range(t+1,min(t+w,e)+1)
                  if not mask & (1<<(i-t-1)))
        return known+sum(sorted(cap[t+w:e],reverse=True)[f-z:])

    table=[{} for _ in range(T+1)]
    for losses in outage_sets(cap[:w],f):
        table[0][(len(losses),sum(1<<(i-1) for i in losses))]=(0,losses)
    for a in range(T):
        # a is a boundary. Extend each prefix for d steps, no intervening reward.
        states=table[a]
        for t in range(a+1,(a+L if a+L<=T else a+1)+1):
            states=advance(states,t)
            for (z,mask),(value,loss) in states.items():
                if t==a+1:
                    retain(table[t],(z,mask),value,loss)
                if a+L<=T:
                    gain=N-residual(t,a+L,z,mask)
                    if gain>0:
                        retain(table[t],(z,mask),value+gain,loss)
        table[a]={}
    value,loss=max(table[-1].values(),key=lambda x:(x[0],-len(x[1])))
    assert schedule(cap,L,N,f,w,loss).total==value
    return value,loss


def augment(cap,L,N,f):
    """Minimize added integer service for equal ceiling on open and closed slots.
    Each window must already have >= f full slots. Returns the added volumes.
    """
    validate(cap,L,f)
    if type(N)!=int or N<=0:
        raise ValueError("expected positive N")
    C=max(cap)
    extra=[0]*len(cap)
    for i in range(len(cap)-L+1):
        if cap[i:i+L].count(C)<f:
            raise ValueError("insufficient saturated slots for this reduction")
        gap=N+f*C-sum(cap[i:i+L])-sum(extra[i:i+L])
        for t in range(i+L-1,i-1,-1):
            if gap<=0:
                break
            inc=min(C-cap[t]-extra[t],gap)
            extra[t]+=inc
            gap-=inc
        if gap>0:
            raise ValueError("infeasible under the common ceiling")
    return tuple(extra)
