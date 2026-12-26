"""Exact family with zero planning premium, positive locked-in cost."""
# SPDX-License-Identifier: MIT
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import archive_plan as fixed
import drifting as free

for m in [*range(1,21),100]:
    H=100*m
    v=[(max(0,t-40),min(H,t+40),t) for i in range(m) for t in
       [100*i+s for s in [39,41,50,60]]]
    u=[(x,y,t//10) for x,y,t in v]
    lock=tuple(i for i in range(len(v)) if i%4!=0)
    plan=tuple(i for i in range(len(v)) if i%4!=1)
    assert fixed.worst([u[i] for i in lock],H,1,1)<=41
    assert free.worst([v[i] for i in lock],H,10,1)>=99
    assert free.worst([v[i] for i in plan],H,10,1)<=41
    assert len(fixed.solve(u,H,41,1,1))==len(free.solve(v,H,41,10,1))==3*m
    assert len(free.solve(v,H,41,10,1,required=lock))==4*m
print("21 repair family instances passed")
