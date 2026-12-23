# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent numerical comparison using a dual entropy bound, all distances allowed."""
import json
from math import comb, log2
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp


def run(b,r):
    # Compute every nonempty intersection and its shell histogram, using
    # bit counts directly. Scores depend on the first-center shell only.
    obs=[]
    for d in range(1,b+1):
        y=(1<<d)-1
        for j in range(r+1):
            a=sum(x.bit_count()==j and (x^y).bit_count()<=r for x in range(1<<b))
            if a:
                obs.append((d,j,a,comb(b,j)))
    dist,shell,count,full=np.array(obs).T
    v=sum(comb(b,i) for i in range(r+1))
    a=sum(comb(b,i) for i in range(r-1))
    m=v-comb(b-1,r)
    p,q=a/v,a/m
    baseline=[b-log2(v),b-log2(m)]
    def kl(t,x):
        return t*log2(t/x)+(1-t)*log2((1-t)/(1-x))
    gaps=[]
    for w in (0.1,0.3,0.5,0.7,0.9):
        counts=np.zeros((max(dist),r+1))
        counts[dist-1,shell]=count
        logs=np.full_like(counts,-np.inf)
        logs[counts>0]=np.log(counts[counts>0])
        ball=np.log([comb(b,k) for k in range(r+1)])
        def dual(x):
            theta=np.r_[0.0,x[1:]]
            uvec=ball+theta
            vvec=logs-(w/(1-w))*theta[None,:]
            first=logsumexp(uvec)
            second=logsumexp(vvec,axis=1)
            val=x[0]-w*first-(1-w)*second
            grad=w*(np.exp(vvec-second[:,None])-np.exp(uvec-first))
            return val,np.column_stack([np.ones(max(dist)),grad[:,1:]])
        candidates=[]
        for init in (np.zeros(r),np.linspace(0.01,-0.28,r),np.linspace(-0.1,0.52,r)):
            start=np.r_[0.,init]
            start[0]=0.1-dual(start)[0].min()
            res=minimize(lambda x:x[0],start,
                         method="SLSQP",jac=lambda x:np.r_[1.,np.zeros(r)],
                         constraints={"type":"ineq","fun":lambda x:dual(x)[0],
                                      "jac":lambda x:dual(x)[1]},
                         options={"maxiter":1000,"ftol":1e-12})
            # Re-evaluate the worst distance at the returned potential.
            # Every potential is a valid converse, regardless of solver status.
            candidates.append(b-(res.x[0]-dual(res.x)[0].min())/np.log(2.))
        est=max(candidates)
        u=1/(1+((1-p)/p)**w*((1-q)/q)**(1-w))
        exact=w*(baseline[0]+kl(u,p))+(1-w)*(baseline[1]+kl(u,q))
        if not -1e-10 <= exact-est <= 1e-7:
            raise ArithmeticError((b,r,w,est,exact))
        gaps.append(abs(est-exact))
    return dict(b=b,r=r,comparisons=len(gaps),largest_absolute_gap=float(max(gaps)))


if __name__=="__main__":
    rows=[run(b,r) for b in range(4,10) for r in range(2,b-1)]
    print(json.dumps(dict(tolerance=1e-7,comparisons=sum(d["comparisons"] for d in rows),
                          largest_absolute_gap=max(d["largest_absolute_gap"] for d in rows),rows=rows),
                     indent=2))
