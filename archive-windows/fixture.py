# SPDX-License-Identifier: MIT
"""Signs synthetic commitment roots only; not an RFC3161 timestamp service."""
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
from hashlib import sha384
from planner import min_peak,plan,feasible
from replay import sample,make

def H(x):return sha384(x).digest()
def node(l,r):
    root=H(b'\1'+l[0]+r[0])
    return root,[(m,p+[(r[0],False)],lim) for m,p,lim in l[1]]+[(m,p+[(l[0],True)],lim) for m,p,lim in r[1]]
def tree(arr):
    if len(arr)==1:return arr[0]
    k=len(arr)//2
    return node(tree(arr[:k]),tree(arr[k:]))

def run():
    events,T=sample()
    jobs=make(events,7,7)
    t=T+7;a,b=4,4
    peak=min_peak(jobs,t,b,a)
    assert peak==4
    cycle=feasible(jobs,[peak-1]*t,b,a,explain=True)
    assert cycle and sum(x[2] for x in cycle)<0
    print("Peak",peak,"predecessor infeasibility cycle weight",sum(x[2] for x in cycle))
    batches=plan(jobs,[peak]*t,b,a)
    sk=MLDSA65PrivateKey.generate()
    pk=sk.public_key()
    roots=0;leaves=0;maxdepth=[0,0];sigbytes=0
    for slot,day in enumerate(batches):
        for token in day:
            cells=[]
            for cell in token:
                items=[]
                for l,r,k in cell:
                    assert l<=slot<=r
                    m=f'synthetic evidence item:{leaves}:{l}:{r}:{k}'.encode()
                    leaves+=1
                    items.append((H(b'\0'+m),[(m,[],2 if k else 4)]))
                cells.append(tree(items))
            root,proofs=tree(cells)
            statement=b'local archival computation only\0'+slot.to_bytes(8,'big')+root
            sig=sk.sign(statement);pk.verify(sig,statement)
            roots+=1;sigbytes+=len(sig)
            for m,p,lim in proofs:
                assert len(p)<=lim
                maxdepth[lim==2]=max(maxdepth[lim==2],len(p))
                digest=H(b'\0'+m)
                for sibling,left in p:
                    digest=H(b'\1'+(sibling+digest if left else digest+sibling))
                assert digest==root
    assert leaves==len(jobs)
    print("Verified",roots,"signed commitments and",leaves,"membership paths")
    print("Max depths flex/strict",maxdepth,"sum raw signature bytes",sigbytes)
if __name__=='__main__':run()
