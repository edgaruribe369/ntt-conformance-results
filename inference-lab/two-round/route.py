# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact two-round planning for a locally normalized two-token router."""
from train import np,softmax
from functools import lru_cache
from scipy.optimize import linprog

def require(ok,name):
    if not ok:
        raise ArithmeticError(name)


@lru_cache(None)
def subsets(h):
    """Include the first branch without loss. Every mask fits in an int."""
    masks=np.arange(1,1<<h,2)
    S=(masks[:,None]>>np.arange(h))&1
    # cost when a single concentrated head at rank j is the only exception
    late=np.cumsum((1-S)[:,::-1],axis=1)[:,::-1]-(1-S)
    regret=(h-1-np.arange(h))-S*late
    return S.astype(bool),regret


@lru_cache(None)
def law(h,prefix=False):
    S,r=subsets(h)
    if prefix:
        good=np.all(S[:,:-1]>=S[:,1:],axis=1)
        S,r=S[good],r[good]
    m=len(S)
    lp=linprog(np.r_[np.zeros(m),1],A_ub=np.column_stack([r.T,-np.ones(h)]),
               b_ub=np.zeros(h),A_eq=[np.r_[np.ones(m),0]],b_eq=[1.],method="highs")
    require(lp.success,"LP")
    f=lp.x[:-1]
    keep=f>1e-11
    require(abs(f.sum()-1)<1e-8 and abs((f@r).max()-lp.fun)<1e-8,'upper certificate')
    dual=-lp.ineqlin.marginals
    if h>2:
        require(abs(dual.sum()-1)<1e-8 and abs((r@dual).min()-lp.fun)<1e-8,'lower certificate')
    if not prefix and h>=3:
        from suffix import solve
        t,pol=solve(h)
        require(abs(float(t)-lp.fun)<1e-8, 'rational value vs full LP')
        return (np.array([[j in sel for j in range(1,h+1)] for _,sel in pol]),
                np.array([float(w) for w,_ in pol]),float(t))
    return S[keep],f[keep]/f[keep].sum(),float(lp.fun)


def online(p,probe,credit,policy='minimax',rng=None):
    """Return label, number of probes, rounds. probe(ids) returns full softmax rows.
    p is a 10-element probability vector. Ties for scores break by smallest
    global class index. Equality to a bound is always queried conservatively.
    """
    order=np.argsort(-p,kind='stable')
    floor=p[order[0]]*(credit+(1-credit)/15)
    use=order[p[order]>=floor-1e-13]
    h=len(use)
    if policy=='serial':
        best,ans,n=-1.,0,0
        for j in use:
            if p[j]<best-1e-13:
                break
            row=probe(np.array([j]))[0]
            a=int(row.argmax())
            v=p[j]*(credit+(1-credit)*row[a])
            n+=1
            if (v,-(15*j+a))>(best,-ans):
                best,ans=v,int(15*j+a)
        return ans,n,n
    if policy=='all':
        use=order
        first=use
    elif policy=='cap':
        first=use
    elif policy=='top1':
        first=use[:1]
    elif policy=='mid':
        first=use[:max(1,h//2)]
    elif policy=='minimax':
        masks,weights,_=law(h)
        first=use[masks[0 if len(weights)==1 else rng.choice(len(weights),p=weights)]]
    else:
        raise ValueError(policy)
    def score(b):
        v=p[b,None]*(credit+(1-credit)*probe(b))
        mx=v.max()
        rows,cols=np.where(v==mx)
        return mx,-int((15*b[rows]+cols).min())
    best=score(first)
    left=np.zeros(len(p),bool)
    left[use]=True
    left[first]=False
    other=np.flatnonzero(left & (p>=best[0]-1e-13))
    if len(other):
        best=max(best,score(other))
    return -best[1],len(first)+len(other),1+int(bool(len(other)))


def curves(P,R,c,truth=None):
    """Compute expectations exactly over randomized policies, with floating scores."""
    n,B=P.shape
    N=np.arange(n)
    I=np.argsort(-P,axis=1,kind='stable')
    p=np.take_along_axis(P,I,axis=1)
    z=R.max(2)
    u=P*(c+(1-c)*z)
    s=np.take_along_axis(u,I,axis=1)
    best=s.max(axis=1)
    floor=p[:,0]*(c+(1-c)/R.shape[2])
    H=(p>=floor[:,None]-1e-13).sum(1)
    K=(p>=best[:,None]-1e-13).sum(1)
    winner=u.argmax(1)
    pred=15*winner+R[N,winner].argmax(1)
    greedy=15*I[:,0]+R[N,I[:,0]].argmax(1)
    require(np.all((K<=H)&(K>=1)),'capacity')
    result={'rows':n,'greedy_diff':int(np.sum(greedy!=pred)),
            'serial':float(K.mean()),'single_parallel':float(H.mean()),
            'H_hist':np.bincount(H,minlength=B+1)[1:].tolist(),
            'K_hist':np.bincount(K,minlength=B+1)[1:].tolist()}
    if truth is not None:
        for name,choice in [('full',pred),('greedy',greedy)]:
            result[name+'_correct']=int(np.sum(choice==truth))
            result[name+'_utility']=float(np.mean((1-c)*(choice==truth)+c*(choice//15==truth//15)))
    for label in ['top1','mid','prefix_mix','minimax']:
        calls=rounds=0
        for h in np.unique(H):
            here=H==h
            if label in ('top1','mid'):
                choices=(np.arange(h)<(1 if label=='top1' else max(1,h//2)))[None,:]
                weights=[1.]
            else:
                choices,weights,_=law(int(h),label=='prefix_mix')
            pp,ss=p[here,:h],s[here,:h]
            for S,w in zip(choices,weights):
                b=ss[:,S].max(1)
                need=(pp>=b[:,None]-1e-13)&(~S)
                seen=need|S
                require(np.all(np.where(seen,ss,-np.inf).max(1)==best[here]),'score mismatch')
                require(np.all(seen.sum(axis=1)>=K[here]),'insufficient probes')
                calls+=w*seen.sum()
                rounds+=w*(seen.shape[0]+np.count_nonzero(need.any(axis=1)))
        result[label]={'calls':float(calls/n),'rounds':float(rounds/n)}
    return result


def evaluate(data,c,temp,check=True):
    P=softmax(data['root']/temp,axis=1)
    R=softmax(data['leaves']/temp,axis=2)
    summary=curves(P,R,c,data['test_y'])
    if check:
        pred=(P[:,:,None]*(c+(1-c)*R)).reshape(len(P),-1).argmax(1)
        rng=np.random.default_rng(510)
        for policy in ('serial','top1','minimax','mid','cap'):
            for i,row in enumerate(P):
                chosen,n,t=online(row,lambda b:R[i,b],c,policy,rng)
                require(chosen==pred[i] and (policy=='serial' or t<=2),'prediction mismatch')
        summary['online_checks']=len(P)*5
    return summary
