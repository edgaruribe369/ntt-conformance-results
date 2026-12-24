# SPDX-License-Identifier: MIT
"""Search for certificates with HiGHS, then prove them with Fraction."""
import json
import numpy as np
from scipy.optimize import linprog
from reserve import F,WEIGHTS,Curve,modes,subsets

def recover(eq,ub):
    """Reconstruct a vertex using the measured active set of linear constraints."""
    mat=lambda pairs:[[float(v) for v in row] for row,rhs in pairs]
    rhs=lambda pairs:[float(b) for row,b in pairs]
    n=len(eq[0][0])
    sol=linprog(np.zeros(n),mat(ub),rhs(ub),mat(eq),rhs(eq),method='highs-ds',
                bounds=(None,None),options={'primal_feasibility_tolerance':1.e-9})
    if not sol.success:
        raise ValueError(sol.message)
    pivots={}
    for row,b in eq+[ub[j] for j,v in enumerate(sol.slack) if abs(v)<1.e-8]:
        r=list(map(F,row))+[b]
        for i,v in sorted(pivots.items()):
            if r[i]:
                r=[x-r[i]*y for x,y in zip(r,v)]
        i=next((j for j in range(n) if r[j]),None)
        if i is None:
            assert r[-1]==0
        else:
            pivots[i]=[x/r[i] for x in r]
        if len(pivots)==n:
            break
    assert len(pivots)==n
    z=[F(0)]*n
    for j,r in sorted(pivots.items(),reverse=True):
        z[j]=r[-1]-sum(a*b for a,b in zip(z,r))
    return z

def generate(P):
    rows=list(subsets(P))
    m=len(P[0])
    H=sum(map(max,zip(*P)))
    R=[list(r)+[-1] for r,v in rows]
    B=[float(v) for r,v in rows]
    lines={}
    def query(x):
        sol=linprog([0]*m+[1],R,B,[[1]*m+[0]],[float(x)],
                    bounds=[(0,None)]*m+[(None,None)],method='highs-ds')
        assert sol.success
        w={j:F(float(-y)).limit_denominator(10000)
           for j,y in enumerate(sol.ineqlin.marginals) if y< -1.e-9}
        a=min(sum(y*rows[j][0][i] for j,y in w.items()) for i in range(m))
        b=sum(y*rows[j][1] for j,y in w.items())
        assert abs(float(a*x-b)-sol.fun)<1.e-8
        lines[a,b]=w
        return a,b
    def refine(l,r):
        if l==r:
            return [l]
        a,b=l
        u,v=r
        x=(v-b)/(u-a)
        y=query(x)
        if y[0]*x-y[1]==a*x-b:
            return [l,r]
        return refine(l,y)[:-1]+refine(y,r)
    delta=(H-1)/1000000
    segments=refine(query(1+delta),query(H-delta))
    X=[F(1)]+[(v-b)/(u-a) for (a,b),(u,v) in zip(segments,segments[1:])]+[H]
    eq=[];ub=[]
    n=m*len(X)
    for i,x in enumerate(X):
        a,b=segments[min(i,len(segments)-1)]
        h=a*x-b
        def block(r):
            return [0]*(i*m)+list(r)+[0]*(n-(i+1)*m)
        eq.append((block([1]*m),x))
        for r,val in rows:
            ub.append((block(r),h+val))
        for j in range(m):
            r=[0]*n
            r[i*m+j]=-1
            if i:
                r[(i-1)*m+j]=1
            ub.append((r,F(0)))
    z=recover(eq,ub)
    out=dict(totals=list(map(str,X)),vectors=[list(map(str,z[i:i+m])) for i in range(0,n,m)],
             dual=[{str(j):str(v) for j,v in lines[line].items()} for line in segments])
    Curve(P,out)
    return out

if __name__=='__main__':
    print(json.dumps({s:generate(list(modes(WEIGHTS,s))) for s in [2,3,4]},indent=2))
