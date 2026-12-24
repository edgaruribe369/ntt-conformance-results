# SPDX-License-Identifier: MIT
"""Measured historical bundle membership plus hypothetical chain-availability policies."""
from fractions import Fraction as F
import json,random
from pathlib import Path
import numpy as np
from planner import optimal, baselines
from oracles import direct,observable,observable_upper

def data():
    d=json.loads(Path("data/node-membership.json").read_text())
    states=d["rows"]; keys=d["fingerprints"]
    for r in states:
        assert int(r["mask"],16).bit_count()==r["count"]
    a=np.array([[(int(r["mask"],16)>>j)&1 for j in range(len(keys))]
                for r in states],dtype=int)
    return a,keys

def ratio(x):return str(x)
def info(a,e=F(4)):
    s,q,c=optimal(a,e); u,f=baselines(a,e)
    tau=None if c is None else str(sum(c[0]))
    return {"rows":int(len(a)),"columns":int(a.shape[1]),
            "min_count":int(a.sum(axis=1).min()),
            "tau":tau,"opt":str(s),"uniform_cover":str(u),
            "randomized_response":str(f)}

def main():
    a,keys=data(); n,m=a.shape
    supports=a.sum(axis=0)
    states=np.unique(a,axis=0)
    base={"release_count":n,"distinct_bundles":len(states),
          "root_fingerprints":m,"common_fingerprints":int((supports==n).sum())}
    thresholds=[]
    for t in sorted(set(supports.tolist()),reverse=True):
        sub=np.unique(a[:,supports<=t],axis=0)
        row=info(sub)
        row.update(max_release_support=t,strict_count=int((supports<=t).sum()))
        thresholds.append(row)
    # Use the complete non-universal roster, a declared migration stress model.
    # Remove duplicate incidence patterns only for the direct LP oracle.
    changing=np.where(supports<n)[0]
    A=np.unique(np.unique(a[:,changing],axis=0),axis=1)
    tau=optimal(A,1)[2]
    assert tau is not None
    cert={"incidence":A.tolist(),"primal":[str(v) for v in tau[0]],
          "dual":[str(v) for v in tau[1]]}
    # Exact transcript witness: three selected actions and three profiles.
    selected=[j for j,x in enumerate(tau[0]) if x>0]
    witnesses=[i for i,y in enumerate(tau[1]) if y>0]
    assert len(selected)==len(witnesses)==3
    assert min(A[:,selected].sum(axis=1))>=2
    assert max(A[witnesses,:].sum(axis=0))<=2
    cert.update(three_actions=selected, three_profiles=witnesses)
    r={}
    for e in (1,2,4,10,100):
        score,_,_=optimal(A,e)
        assert abs(float(score)-direct(A,e))<1e-8
        delta_records=[]
        for delta in (0,.001,.01,.05,.1,.25,.5):
            v=observable(A,e,delta)
            b=min(observable_upper(A,i,delta) for i in range(len(A)))
            assert v<=b+1e-8
            assert abs(v-min(1.,2*delta))<1e-8
            delta_records.append({"delta":delta,"opt":round(v,10),"upper":round(b,10)})
        r[str(e)]={"report_only":str(score),"observed":delta_records}
    # Hypothetical inventories sampled independently of observed utility.
    rng=random.Random(20261224); experiments=[]
    for k in (2,4,8,16,32):
        vals=[]; fail=0; counts={}
        for _ in range(100):
            cols=sorted(rng.sample(changing.tolist(),k))
            sub=np.unique(a[:,cols],axis=0)
            s,q,c=optimal(sub,4)
            if c is None:
                fail+=1; continue
            u,f=baselines(sub,4)
            vals.append((float(s),float(u),float(f)))
            tau=str(sum(c[0]));counts[tau]=counts.get(tau,0)+1
        z=np.array(vals)
        experiments.append({"k":k,"complete":100-fail,"incomplete":fail,
            "median_opt":None if fail==100 else round(float(np.median(z[:,0])),8),
            "median_uniform_cover":None if fail==100 else round(float(np.median(z[:,1])),8),
            "median_randomized_response":None if fail==100 else round(float(np.median(z[:,2])),8),
            "cover_values":counts})
    print(json.dumps({"dataset":base,"support_ceiling":thresholds,
        "changing_roster_witness":cert,"privacy_sweep":r,
        "sampled_portfolios":experiments},indent=2))
if __name__=="__main__":main()
