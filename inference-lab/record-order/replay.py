# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""In-memory TLS replay of byte-exact public objects with optional added lab signatures."""
import argparse, json, math, ssl, sys
from pathlib import Path
from fractions import Fraction as F
import cryptography
from cryptography.hazmat.backends.openssl import backend
from cryptography.hazmat.primitives.asymmetric import mldsa,ed25519
from corpus import HERE,corpus,require
from frames import solve,plan,split,divup
from game import cost,verify

D=b'Edgar Uribe / record order / v1\x00'
POWER=tuple(2**i for i in range(6,15))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=HERE/'data')
    parser.add_argument('--tls',type=Path,default=HERE.parent/'tls-padding')
    args=parser.parse_args()
    sys.path.insert(0,str(args.tls.resolve()))
    from wire import connection
    sets,stats=corpus(args.data)
    require(stats==json.loads((HERE/'corpus-results.json').read_text()),'source results')
    policies=json.loads((HERE/'policies.json').read_text())
    cipher,transfer=connection()
    m=mldsa.MLDSA65PrivateKey.generate()
    e=ed25519.Ed25519PrivateKey.generate()
    mt,et=m.public_key(),e.public_key()
    totals=dict(objects=0,signatures_made=0,signature_checks=0,tls_records=0,tls_bytes=0,
                frames=0,streams=0,order_comparisons=0,unit_size_checks=0)
    runs={}
    for catalog,values in sets.items():
        totals['objects']+=len(values)
        domain=D+catalog.encode()+b'\0'
        raw=[len(x).to_bytes(4,'big')+x for x in values]
        wrapped=[x+e.sign(b'E'+domain+x)+m.sign(b'M'+domain+x) for x in raw]
        require(all(len(a)+3373==len(b) for a,b in zip(raw,wrapped)),'signatures')
        totals['signatures_made']+=2*len(raw)
        for mode,frames in [('source',raw),('signed',wrapped)]:
            key=catalog+'_'+mode
            sizes=list(map(len,frames))
            def stream(order,words,b):
                trace=[]
                totals['streams']+=1
                require(len(words)*b==len(order),'blocks')
                for j,word in enumerate(words):
                    ix=order[b*j:b*j+b]
                    block=b''.join(frames[i] for i in ix)
                    require(len(block)<=sum(word),'capacity')
                    output=block.ljust(sum(word),b'\0')
                    pos=0
                    chunks=[]
                    for expect in word:
                        size,got=transfer(output[pos:pos+expect])
                        pos+=expect
                        require(size==expect+22,'record length')
                        chunks.append(got)
                        trace.append(size)
                    received=b''.join(chunks)
                    pos=0
                    for i in ix:
                        n=int.from_bytes(received[pos:pos+4],'big')
                        payload=received[pos:pos+n+4]
                        require(payload==raw[i],'restored')
                        pos+=n+4
                        if mode=='signed':
                            et.verify(received[pos:pos+64],b'E'+domain+payload)
                            mt.verify(received[pos+64:pos+3373],b'M'+domain+payload)
                            totals['signature_checks']+=2
                            pos+=3373
                        totals['frames']+=1
                    require(pos==len(block) and not any(received[pos:]),'padding')
                totals['tls_records']+=len(trace)
                totals['tls_bytes']+=sum(trace)
                return trace

            def exercise(policy,compact=False):
                b=policy['b']
                order=list(range(len(values)))*(b//math.gcd(len(values),b))
                t=stream(order,plan(policy,order,compact),b)
                backwards=order[::-1]
                other=stream(backwards,plan(policy,backwards,compact),b)
                require(t==other,'ordered TLS lengths')
                totals['order_comparisons']+=1
                if not compact:
                    require(sum(t)*policy['denominator']==len(order)*policy['cost_numerator'],'cost model')
                return dict(objects=len(order),bytes=sum(t),records=len(t),unit=policy['unit'],
                    residue=policy['residue'],bytes_per_object=round(sum(t)/len(order),9))

            ids=list(range(len(values)))
            direct=stream(ids,[(size,) for size in sizes],1)
            require(sum(direct)==sum(sizes)+22*len(ids),'direct')
            maxa=max(sizes)
            fixed=stream(ids,[(maxa,)]*len(ids),1)
            require(len(set(fixed))==1,'fixed')
            grid=solve(sizes,units=POWER)
            d=dict(unpadded=sum(direct),fixed=sum(fixed),power=exercise(grid),batches={})
            for b in (1,2,4,8):
                model=solve(sizes,b)
                d['batches'][str(b)]=dict(stationary=exercise(model),compact=exercise(model,True))
            d['small_chunks']=exercise(solve(sizes,1,512))
            bydate=sorted(ids,key=stats['start_dates'].__getitem__) if catalog=='certifi' else ids
            head=bydate[:len(ids)//2]
            later=bydate[len(ids)//2:]
            future={}
            for tag,units in [('all',None),('grid',POWER)]:
                unit=solve([sizes[i] for i in head],units=units)['unit']
                w=[(unit,)*divup(sizes[i],unit) for i in later]
                seq=stream(later,w,1)
                back=stream(later[::-1],w[::-1],1)
                require(seq==back,'date split')
                totals['order_comparisons']+=1
                future[tag]=dict(unit=unit,count=len(later),total_bytes=sum(seq))
            d['later']=future
            supported=set()
            for label in (key,key+'_cap'):
                cert=policies[label]
                verify(sizes,cert,label.endswith('_cap'))
                supported.update(int(x) for x in cert['units'])
            for unit in sorted(supported):
                words=[(unit,)*divup(x,unit) for x in sizes]
                a=stream(ids,words,1)
                other=stream(ids[::-1],words[::-1],1)
                require(a==other and set(a)=={unit+22},'support word')
                totals['order_comparisons']+=1
                for x,word in zip(sizes,words):
                    require(F((unit+22)*len(word),x+22)==cost(x,unit),'individual cost')
                    totals['unit_size_checks']+=1
            d['support_union']=len(supported)
            runs[key]=d
    return dict(scope='Public data, laboratory ordering and local TLS. Frames repeated for each control, support unit and reversed ordering. Original signatures remain unchanged. No archive is installed.',
                runtime=dict(tls=ssl.OPENSSL_VERSION,cipher=cipher,backend=backend.openssl_version_text(),
                             cryptography=cryptography.__version__),totals=totals,results=runs)

if __name__=='__main__':print(json.dumps(main(),indent=2))
