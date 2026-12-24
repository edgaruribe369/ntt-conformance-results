# SPDX-License-Identifier: MIT
"""Stock-based LP, checked using primal, dual and full inventory replay."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from fractions import Fraction as F

MENU = [(40,28,44,0,28), (0,40,40,32,28), (28,43,27,2,40),
        (36,0,36,36,32), (33,40,3,36,28)]

def read_rationals(arr):
    return [F(float(u)).limit_denominator(10**6) for u in arr]

def stock_tree(P,k):
    """At a history, u = available, t = retained after consuming D."""
    P=np.asarray(P)
    assert P.dtype.kind in 'iu'
    m=len(P[0])
    d=len(P)
    D=int(sum(P[0]))
    assert np.all(P>=0) and np.all(P.sum(axis=1)==D) and k>=0
    N=sum(d**j for j in range(k+1))
    n=m+2*m*N
    entries=[]
    bounds=[]
    def upper(p,q,c):
        j=len(bounds)
        entries.extend([(j,p,1),(j,q,-1)])
        bounds.append(int(c))
    eq=[]
    for h in range(N):
        for i in range(m):
            u=(1+2*h)*m+i
            t=u+m
            upper(u,i,0)
            upper(t,u,0)
            if h:
                parent,a=divmod(h-1,d)
                upper(u,(2+2*parent)*m+i,P[a,i])
            eq.extend([(h,u,1),(h,t,-1)])
    def sparse(entries,r):
        i,j,v=zip(*entries)
        return coo_matrix((v,(i,j)),shape=(r,n)).tocsr()
    A=sparse(entries,len(bounds))
    E=sparse(eq,N)
    B=np.full(N,D)
    c=np.zeros(n)
    c[:m]=1
    out=linprog(c,A,bounds,E,B,method="highs-ds",options={
        'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
    assert out.success,out.message
    x=out.x
    y=out.ineqlin.marginals
    z=out.eqlin.marginals
    err=max(0,-min(x),max(A@x-bounds),max(abs(E@x-B)),max(y),
            max(A.T@y+E.T@z-c),abs(out.fun-(y@bounds+z@B)))
    assert err<1.e-7

    # Recover exact primal and dual candidates and verify every inequality.
    x,y,z=map(read_rationals,(x,y,z))
    left=[F(0)]*len(bounds)
    service=[F(0)]*N
    dual=[F(0)]*n
    for i,j,v in entries:
        left[i]+=v*x[j]
        dual[j]+=v*y[i]
    for i,j,v in eq:
        service[i]+=v*x[j]
        dual[j]+=v*z[i]
    assert min(x)>=0 and all(a<=b for a,b in zip(left,bounds,strict=True))
    assert all(u==D for u in service)
    assert max(y)<=0 and all(a<=int(j<m) for j,a in enumerate(dual))
    cost=sum(x[:m])
    assert cost==sum(a*b for a,b in zip(y,bounds,strict=True))+D*sum(z)
    # Physical replay starts full and stores all that fits.
    cap=x[:m]
    post=[]
    for h in range(N):
        pre=cap
        if h:
            parent,a=divmod(h-1,d)
            pre=[min(cap[i],post[parent][i]+int(P[a,i])) for i in range(m)]
        ptr=(1+2*h)*m
        draw=[x[ptr+i]-x[ptr+m+i] for i in range(m)]
        assert sum(draw)==D and min(draw)>=0
        post.append([pre[i]-draw[i] for i in range(m)])
        assert min(post[-1])>=0
    return cost,N,err

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions for exact verification")
    cost,count,err=stock_tree(MENU,2)
    assert cost==F(898,5)
    print('base menu',cost)
    peak=err
    nodes=count
    for j in range(31):
        # Scale by 15 to retain integer inputs, including the breakpoint.
        P=(np.array(MENU)*15).tolist()
        P.append([450-j,645,435-j,j,570+j])
        c,n,e=stock_tree(P,2)
        peak=max(peak,e)
        nodes+=n
        t=F(j,15)
        assert c/15==max(F(898,5),(5572-3*t)/31)
        print(t,c/15)
    print('32 exact primal and dual pairs,',nodes,'nodes, peak numerical residual',peak)
