# SPDX-License-Identifier: MIT
"""Isolated synthetic trust-service control, NOT an MTC or LDP wire encoder.

Cryptographic objects are disposable in-memory test values. The fixed-size
record is a research receipt, not a standardized X.509 object. Explicit
Merkle proofs authorize its two subtrees against a synthetic signed checkpoint.
"""
from hashlib import sha256
from functools import lru_cache
from random import Random
from struct import Struct,pack
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA44PrivateKey
from refresh import Receipt,counts,worst_certificate,replay
import cryptography


def H(data):return sha256(data).digest()
def split(a,b):return a+(1<<((b-a-1).bit_length()-1))

def lca(a,b,s,e):
    while b-a>1:
        m=split(a,b)
        if e<=m:b=m
        elif s>=m:a=m
        else:break
    return a,b

def cover(s,e):
    if e-s==1:return (s,e),(e,e)
    a,b=lca(0,e,s,e);m=split(a,b)
    return lca(a,m,s,m),lca(m,b,m,e)

RECORD=Struct('!II9Q64s')

class Log:
    def __init__(self,i):self.id=i;self.leaves=[];self.lm=0
    @lru_cache(None)
    def root(self,a,b):
        if a==b:return H(b'')
        if b-a==1:return H(b'\x00'+self.leaves[a])
        m=split(a,b);return H(b'\x01'+self.root(a,m)+self.root(m,b))
    def proof(self,a,b,s,e):
        if s==a and e==b:return []
        m=split(a,b)
        if e<=m:return self.proof(a,m,s,e)+[self.root(m,b)]
        if s>=m:return self.proof(m,b,s,e)+[self.root(a,m)]
        raise AssertionError('not a node')
    def allocate(self,number,job,keys):
        s=len(self.leaves)
        for _ in range(number):self.leaves.append(pack('!II',self.id,len(self.leaves))+b'synthetic entry')
        e=len(self.leaves);self.lm+=1;(a,b),(c,d)=cover(s,e)
        root=self.root(0,e);body=pack('!IIQ',self.id,1,e)+root
        message=b'SYNTHETIC-SIGNED-CHECKPOINT\x00'+body
        signatures=tuple(k.sign(message) for k in keys)
        record=RECORD.pack(self.id,1,self.lm,s,e,job.release,job.keep,a,b,c,d,self.root(a,b)+self.root(c,d))
        proofs=(tuple(self.proof(0,e,a,b)),tuple(self.proof(0,e,c,d)) if c<d else ())
        return record,root,signatures,proofs


def verify_node(size,a,b,v,path,root):
    if a==b:return v==H(b'') and not path
    # Independent verifier: descend with interval bounds and derive sibling
    # direction; fold digests from child towards checkpoint.
    start,end=0,size;dirs=[]
    while (start,end)!=(a,b):
        n=end-start
        if n<=1:return False
        k=1<<((n-1).bit_length()-1);m=start+k
        if b<=m:end=m;dirs.append(False)
        elif a>=m:start=m;dirs.append(True)
        else:return False
    if len(path)!=len(dirs):return False
    for x,right in zip(path,reversed(dirs)):
        v=H(b'\x01'+(x+v if right else v+x))
    return v==root


def authenticate(packet,keys,job):
    record,root,sigs,proofs=packet
    ca,log,lm,s,e,r,keep,a,b,c,d,digests=RECORD.unpack(record)
    assert r==job.release and keep==job.keep and (a,b)==cover(s,e)[0] and (c,d)==cover(s,e)[1]
    msg=b'SYNTHETIC-SIGNED-CHECKPOINT\x00'+pack('!IIQ',ca,log,e)+root
    for k,sig in zip(keys,sigs):k.verify(sig,msg)
    assert verify_node(e,a,b,digests[:32],proofs[0],root)
    assert verify_node(e,c,d,digests[32:],proofs[1],root)
    return record


def main():
    rng=Random(7704);jobs=[Receipt(t,t+4,t+11) for t in range(36) for _ in range(1+rng.randrange(3))];T=40
    cap=[4 if t%5 else 3 for t in range(T)];f=2
    R,D,E=counts(jobs,T);m,w=worst_certificate(R,D,E,cap,f);assert m is not None
    keys=[MLDSA44PrivateKey.generate(),MLDSA44PrivateKey.generate()];pub=[k.public_key() for k in keys]
    logs=[Log(i) for i in range(4)];packets=[logs[i%4].allocate(1+rng.randrange(7),j,keys) for i,j in enumerate(jobs)]
    fs=w[2];plan,res=replay(jobs,cap,[m]*T,f,fs)
    held={};signatures=proofs=0;peak=0;bytes_=[];lengths=set()
    for t,ids in enumerate(plan):
        for i in list(held):
            if jobs[i].keep<t:del held[i]
        for i in ids:
            p=packets[i];record=authenticate(p,pub,jobs[i]);held[i]=record
            signatures+=len(p[2]);proofs+=len(p[3]);lengths.update(map(len,p[2]))
            bytes_.append(len(p[0])+len(p[1])+sum(map(len,p[2]))+32*sum(map(len,p[3])))
        # All records on their guaranteed service window remain present.
        assert all(i in held for i,j in enumerate(jobs) if j.due<=t<=j.keep)
        assert len(held)==res[t]
        peak=max(peak,sum(map(len,held.values())))
    print('cryptography',cryptography.__version__,'synthetic logs',len(logs),'receipts',len(jobs))
    print('verified ML-DSA-44 signatures',signatures,'subtree checks (including empty)',proofs,'signature byte sizes',sorted(lengths))
    print('packed record payload bytes',RECORD.size,'raw checkpoint packet bytes range (excluding framing)',min(bytes_),max(bytes_))
    print('two planned blackout slots',fs,'exact peak slots',m,'replayed peak packed payload bytes',peak)
    print('no production keys, full MTC or LDP conformance, or real network traffic')

if __name__=='__main__':main()
