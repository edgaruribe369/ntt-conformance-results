# SPDX-License-Identifier: MIT
"""Synthetic local Merkle proof and raw ML-DSA signature fixture.
Not an MTC wire encoder or a relying-party implementation.
Never supply production keys. TemporaryDirectory cleans keys on normal exit.
"""
from depth_tests import cover,split
from plan import plan,depth,replay
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
from hashlib import sha256
from struct import pack
from random import Random
from subprocess import run,check_output

def h(x): return sha256(x).digest()

def exercise(folder):
    # Raw signature sizes of OpenSSL's FIPS 204 implementations. Each signer
    # works on the exact same synthetic transcript with explicit bounds.
    keys=[]
    for variant in ('ML-DSA-44','ML-DSA-65','ML-DSA-87'):
        sk=folder/(variant+'.priv.pem'); pk=folder/(variant+'.pub.pem')
        run(['openssl','genpkey','-algorithm',variant,'-out',str(sk)],check=True)
        run(['openssl','pkey','-in',str(sk),'-pubout','-out',str(pk)],check=True)
        keys.append((variant,sk,pk))
    rng=Random(1009)
    proofs=signatures=landmarks=roots=0
    observed={}
    for case in range(8):
        batches=[(t,rng.randint(1,11),t+rng.randint(8,16)) for t in range(25+case)]
        times=list(range(batches[-1][0]+6))
        W=5; limit=5; B=2**(limit+1)
        alloc,_=plan(batches,times,W,len(times),B,None,limit)
        assert alloc is not None
        ok,stats=replay(batches,alloc,W,len(times),B,None,limit)
        assert ok; landmarks+=len(alloc)
        total=sum(c for a,c,e in batches)
        # Test log leaves are opaque deterministic records, not actual certs.
        leaves=[pack('!QQ',case,i)+b'synthetic test entry' for i in range(total)]
        @lru_cache(None)
        def root(a,b):
            if a==b: return h(b'')
            if b-a==1: return h(b'\0'+leaves[a])
            m=split(a,b); return h(b'\1'+root(a,m)+root(m,b))
        def proof(a,b,i):
            if b-a==1:return []
            m=split(a,b)
            return proof(a,m,i)+[root(m,b)] if i<m else proof(m,b,i)+[root(a,m)]
        def verify(a,b,i,P,R):
            # Independently recover path directions from the relative index
            # and recursive node sizes, then fold the sibling list.
            u=i-a; n=b-a; dirs=[]
            while n>1:
                k=1<<((n-1).bit_length()-1) if n>2 else 1
                # largest power of two strictly less than n
                assert 1<=k<n and 2*k>=n
                right=u>=k;dirs.append(right)
                if right: u-=k; n-=k
                else: n=k
            if len(P)!=len(dirs): return False
            v=h(b'\0'+leaves[i])
            for right,sib in zip(reversed(dirs),P):
                v=h(b'\1'+(sib+v if right else v+sib))
            return v==R
        prev=0
        for t in alloc:
            end=sum(c for a,c,e in batches if a<=t)
            actual=0
            for a,b in cover(prev,end):
                if a==b: continue
                R=root(a,b); roots+=1
                msg=folder/'msg';sig=folder/'sig'
                msg.write_bytes(b'EDGAR-URIBE-SYNTHETIC-LANDMARK\0'+pack('!QQQ',case,a,b)+R)
                for variant,sk,pk in keys:
                    run(['openssl','pkeyutl','-sign','-rawin','-inkey',str(sk),
                         '-in',str(msg),'-out',str(sig)],check=True)
                    run(['openssl','pkeyutl','-verify','-rawin','-pubin','-inkey',str(pk),
                         '-in',str(msg),'-sigfile',str(sig)],check=True,capture_output=True)
                    z=sig.stat().st_size
                    assert observed.setdefault(variant,z)==z
                    signatures+=1
                for i in range(max(a,prev),min(b,end)):
                    P=proof(a,b,i); assert verify(a,b,i,P,R)
                    proofs+=1; actual=max(actual,len(P))
            assert actual==depth(prev,end) and actual<=limit
            prev=end
        assert prev==total
    print(check_output(['openssl','version'],text=True).strip())
    print("cases",8,"landmarks",landmarks,"nonempty subtrees",roots,
          "raw signed roots verified",signatures,"leaf proofs verified",proofs)
    print("signature sizes by variant",observed)

if __name__=='__main__':
    with TemporaryDirectory(dir='.') as d:
        exercise(Path(d).resolve())
