# SPDX-License-Identifier: MIT
"""Independent MILP over explicit outage sets (numeric cross-check)."""
import numpy as np
from itertools import product,combinations
from scipy.optimize import milp,Bounds,LinearConstraint
from reserve import solve,constraints
from replay import sample
cases=0
for h,m,f in product((5,10),(1,4,16,64),(0,1,2)):
    scope,_=sample(m)
    cons,n,_=constraints(scope,2**h)
    mat=[]; rhs=[]
    for inds,r in cons:
        for dead in combinations(inds,min(f,len(inds))):
            a=np.zeros(n);a[[i for i in inds if i not in dead]]=1
            mat.append(a);rhs.append(r)
    res=milp(np.ones(n),integrality=np.ones(n),bounds=Bounds(0,np.inf),
             constraints=LinearConstraint(np.asarray(mat),rhs,np.inf),
             options=dict(mip_rel_gap=0))
    x,_=solve(scope,2**h,f)
    assert res.success and abs(res.fun-sum(x))<1e-6
    cases+=1
print(cases,"MILP objectives matched (zero relative gap requested)")
