# SPDX-License-Identifier: MIT
from batch import *
from oracle import *
from random import Random
from math import isclose
r=Random(20261224)
cells=0;lp=0;targets=0
for case in range(280):
    n=r.randrange(1,7);h=r.randrange(1,5)
    services=[[(r.randrange(1<<n),r.randrange(10)) for _ in range(r.randrange(1,5))] for _ in range(h)]
    table=cost_table(n,services)
    for budget in range(0,10*h+1,3):
        b=enumerate_plans(n,services,budget)
        exact=sorted(m for m in b if m and not any(m!=a and m&a==m for a in b))
        assert maximal(n,table,budget)==exact
        ss,_,_=sparse(n,services,budget)
        assert sorted(ss)==exact
        for m,(c,w) in ss.items():assert evaluate(n,services,w)==(m,c) and b[m]==c
        cells+=1
    budget=r.randrange(10*h+1)
    for e in [1,2,4]:
        a=solve(n,services,budget,e);b=direct(n,services,budget,e)
        assert isclose(float(a['value']),b,abs_tol=2e-8)
        lp+=1
    if case<80:
        for target in [F(1,4),F(3,4),F(1)]:
            result=budget_for(n,services,4,target)
            want=next((k for k in range(10*h+1) if direct(n,services,k,4)>=float(target)-1e-8),None)
            assert result==want
            targets+=1
print("enumerated frontier and sparse comparisons",cells)
print("direct uncompressed privacy LP comparisons",lp)
print("minimum price controls",targets)
# Exact global-product optimum on singleton rosters; test all closed-form points
npoints=0
for n in range(2,10):
    for h in [1,2,3,4,8,16]:
        for e in [1,2,4,10]:
            services=[[(1<<i,0) for i in range(n)]]*h
            a=solve(n,services,0,e)
            expected=(e**(1/h)/(e**(1/h)+n-1))**h
            b,_=independent_upper(n,services,e)
            assert a["value"]==F(e,e+n-1)
            assert isclose(b,expected,rel_tol=1e-12)
            conservative,_,q=independent_certificate(n,services,e)
            assert float(conservative)+1e-14>=expected and float(conservative)-expected<1e-7 and F(e)*q**h<=1
            assert isclose(independent_equal(n,services,e),expected,rel_tol=1e-10)
            npoints+=1
print("singleton tightness cases",npoints)
# Draw arbitrary product mechanisms. Check against actual global ratio,
# not a sum of declared per-service privacy budgets.
controls=0
for _ in range(300):
    n=r.randrange(2,7);h=r.randrange(1,6);m=r.randrange(2,7)
    services=[[(r.randrange(1<<n),0) for k in range(m)] for t in range(h)]
    Q=np.array([[[r.random()+.05 for k in range(m)] for i in range(n)] for t in range(h)])
    Q/=Q.sum(axis=2,keepdims=True)
    E=max(float(np.prod(np.max(Q[:,i,:]/Q[:,j,:],axis=1))) for i in range(n) for j in range(n))
    success=min(float(np.prod([sum(Q[t,i,k] for k,(a,c) in enumerate(services[t]) if a>>i&1) for t in range(h)])) for i in range(n))
    bound,_=independent_upper(n,services,E)
    assert success<=bound+1e-12
    controls+=1
print("admissible heterogeneous product-channel controls",controls)
