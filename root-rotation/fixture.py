# SPDX-License-Identifier: MIT
"""Ephemeral signed TUF-format fixtures. No trusted repository writes."""
import hashlib, json, subprocess, tempfile
from pathlib import Path
from dataclasses import asdict
from cryptography.hazmat.primitives import serialization as ser
from cryptography.hazmat.primitives.asymmetric import ed25519, mldsa
from history import canonical
from plan import Model

ED=ed25519.Ed25519PrivateKey
ALG={44:mldsa.MLDSA44PrivateKey,65:mldsa.MLDSA65PrivateKey,87:mldsa.MLDSA87PrivateKey}
SIZES={44:2420,65:3309,87:4627}
def wire(obj):
    return json.dumps(obj,separators=(',',':'),sort_keys=True).encode('ascii')

def item(key,suite):
    if suite:
        public=key.public_key().public_bytes(ser.Encoding.PEM,ser.PublicFormat.SubjectPublicKeyInfo).decode()
        typ,scheme='ml-dsa',f'ml-dsa-{suite}/1'
    else:
        public=key.public_key().public_bytes_raw().hex()
        typ=scheme='ed25519'
    return dict(keytype=typ,scheme=scheme,keyval={'public':public})

def kid(record):
    return hashlib.sha256(canonical(record).encode()).hexdigest()

def message(body,suite):
    data=canonical(body).encode()
    return b'tuf\x01'+hashlib.sha512(data).digest() if suite else data

def verify(record,body,sig,cli):
    typ=record['keytype']
    scheme=record['scheme']
    data=record['keyval']['public']
    if typ=='ed25519' and scheme=='ed25519':
        key=ed25519.Ed25519PublicKey.from_public_bytes(bytes.fromhex(data))
        signed=canonical(body).encode()
    else:
        assert typ=='ml-dsa'
        level={f'ml-dsa-{k}/1':k for k in ALG}[scheme]
        key=ser.load_pem_public_key(data.encode())
        assert isinstance(key,getattr(mldsa,f'MLDSA{level}PublicKey'))
        signed=bytes([116,117,102,1])+hashlib.sha512(canonical(body).encode()).digest()
        assert len(signed)==68
    key.verify(sig,signed)
    if cli:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
            p=Path(tmp)
            (p/'pub').write_bytes(key.public_bytes(ser.Encoding.PEM,ser.PublicFormat.SubjectPublicKeyInfo))
            (p/'msg').write_bytes(signed)
            (p/'sig').write_bytes(sig)
            subprocess.run(['openssl','pkeyutl','-verify','-pubin','-inkey','pub','-rawin',
                            '-in','msg','-sigfile','sig'],cwd=tmp,check=True,stdout=subprocess.DEVNULL)

class Lab:
    def __init__(self,n,t,suite):
        self.n,self.t,self.suite=n,t,suite
        self.private={}
        self.records={}
        def make(level):
            key=(ALG[level] if level else ED).generate()
            rec=item(key,level)
            name=kid(rec)
            assert name not in self.private
            self.private[name]=key
            self.records[name]=rec
            return name
        self.old=[make(None) for _ in range(n)]
        self.new=[make(suite) for _ in range(n)]
        self.other={name:make(None) for name in ['timestamp','snapshot','targets']}

    def body(self,j,v):
        ids=self.new[:j]+self.old[j:]
        roles={name:dict(threshold=1,keyids=[k]) for name,k in self.other.items()}
        roles['root']=dict(threshold=self.t,keyids=ids)
        result=dict(_type='root',spec_version='1.0.37',version=v,expires='2031-01-01T00:00:00Z',
                    consistent_snapshot=True,roles=roles,
                    keys={key:self.records[key] for key in ids+list(self.other.values())})

        return result

    def model(self,early=False):
        def unsigned(j):
            return len(wire(dict(signed=self.body(j,100),signatures=[])))-1
        def price(length):
            return len(wire(dict(keyid='a'*64,sig='00'*length)))+1
        if early=='threshold':
            floor=tuple(self.t if j>=self.t else 0 for j in range(self.n+1))
        else:
            floor=tuple(min(i,self.t) for i in range(self.n+1)) if early else ()
        return Model(self.n,self.t,unsigned(0),unsigned(1)-unsigned(0),price(64),price(SIZES[self.suite]),
                     floor)

    def emit(self,i,j,v,cli=False,early=False):
        before=self.body(i,v-1)
        body=self.body(j,v)
        n,t=self.n,self.t
        model=self.model(early)
        need=model.quota(j)
        selected=self.old[j:j+t-need]+self.new[:need]+self.old[i:i+max(0,need-i)]
        rows=[]
        for name in selected:
            level=self.suite if name in self.new else None
            sig=self.private[name].sign(message(body,level))
            assert len(sig)==(SIZES[level] if level else 64)
            rows.append(dict(keyid=name,sig=sig.hex()))
        raw=wire(dict(signatures=rows,signed=body))
        parsed=json.loads(raw)
        current=parsed['signed']
        assert current==body and current['version']==before['version']+1
        seen=set()
        for row in parsed['signatures']:
            name=row['keyid']
            assert name not in seen
            seen.add(name)
            rec=(before['keys']|current['keys'])[name]
            assert kid(rec)==name
            verify(rec,current,bytes.fromhex(row['sig']),cli)
        for state,obj in ((i,before),(j,current)):
            role=obj['roles']['root']
            assert len(seen.intersection(role['keyids']))>=role['threshold']
            assert len(seen.intersection(self.new[:state]))>=model.quota(state)
        assert model.cost(i,j)==len(raw)
        return [i,j,len(raw),len(rows)]

def run():
    data={}
    for suite in ALG:
        lab=Lab(5,3,suite)
        for early in (False,True):
            m=lab.model(early)
            edges=[lab.emit(i,j,101,True,early) for j in range(1,6) for i in range(j)]
            frontier=[m.report(m.greedy(m.base(5)+k*m.c)) for k in range(4)]
            path=frontier[0]['path']
            chain=[lab.emit(i,j,101+k,False,early) for k,(i,j) in enumerate(zip(path,path[1:]))]
            data[f'{suite}-{early}']=dict(params=asdict(m),edges=edges,frontier=frontier,chain=chain)
        n={44:92,65:68,87:50}[suite]
        large=Lab(n,2*n//3+1,suite)
        for early in (False,True):
            m=large.model(early)
            cap=512000
            path=m.greedy(cap)
            assert m.cost(0,n)>cap and len(path)==3
            assert m.a==2403+262*(n-5)+len(str(m.t))-1
            direct=large.emit(0,n,101,False,early)
            staged=[large.emit(i,j,101+k,False,early) for k,(i,j) in enumerate(zip(path,path[1:]))]
            data[f'large-{suite}-{early}']=dict(params=asdict(m),direct=direct,
                                              staged=staged,chosen=m.report(path))
        if suite==65:
            for cap in [511720,511719]:
                for early in [False,True,'threshold']:
                    m=large.model(early)
                    path=m.greedy(cap)
                    assert path==(0,45+int(cap==511719),68)
                    staged=[large.emit(i,j,101+k,False,early) for k,(i,j) in enumerate(zip(path,path[1:]))]
                    data[f'boundary-{cap}-{early}']=dict(params=asdict(m),staged=staged,chosen=m.report(path))
    return data

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(run(),indent=2))
