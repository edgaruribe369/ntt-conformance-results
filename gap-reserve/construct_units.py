# SPDX-License-Identifier: MIT
"""Find integer witnesses. units.py checks every entry independently of HiGHS."""
from construct import generate,subsets,linprog
from units import F,WEIGHTS,Curve,modes,quantize,recurrence,json,D

def find(s):
    P=[tuple(F(v,D) for v in quantize(p)) for p in modes(WEIGHTS,s)]
    cert=generate(P)
    X=recurrence(s,Curve(P,cert))
    N=len(X)*5
    ub=[];eq=[]
    for i,x in enumerate(X):
        def block(r):
            return [0]*(i*5)+list(r)+[0]*(N-i*5-5)
        eq.append((block([1]*5),x))
        for r,v in subsets(P):
            ub.append((block(r),int(v*D)+X[min(i+1,len(X)-1)]-D))
        if i>0:
            for j in range(5):
                z=[0]*N
                z[i*5+j]=-1
                z[i*5+j-5]=1
                ub.append((z,0))
    sol=linprog([0]*N,*zip(*ub),*zip(*eq),integrality=1)
    assert sol.success
    return dict(fractional=cert,integer=sol.x.reshape(-1,5).round().astype(int).tolist())

if __name__=='__main__':
    print(json.dumps({s:find(s) for s in [2,3,4]},indent=2))
