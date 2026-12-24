# SPDX-License-Identifier: MIT
"""Independently verify batched C++ results by subset enumeration."""
from random import Random
from itertools import product
import subprocess,sys
from verify import rand_tree
from planner import oracle

r=Random(20261224)
tests=[];truth=[]
for k in range(500):
    n=r.randint(2,10)
    ch,w,e=rand_tree(r,n);q=[0];pa={0:-1}
    for v in q:
        for u in ch[v]:
            pa[u]=q.index(v);q.append(u)
    cont=[f"{len(q)} 0"]+[f"{pa[v]} {w.get(v,0)} {int(v in e)}" for v in q]
    vals=[]
    for j in range(8):
        F=[0]+sorted(r.sample(range(1,150),3))
        cont.append(" ".join(map(str,F[1:])))
        vals.append(oracle(ch,w,e,0,F,3))
    tests.append("\n".join(cont));truth.append(vals)
buf="500\n"+"\n".join(tests)+"\n"
out=subprocess.check_output([sys.argv[1]],input=buf,text=True)
assert len(out.splitlines())==len(truth)
for line,expected in zip(out.splitlines(),truth):
    assert list(map(int,line.split()))[:8]==expected
print("500 batched trees, 4000 explicit-partition optimum comparisons passed.")
