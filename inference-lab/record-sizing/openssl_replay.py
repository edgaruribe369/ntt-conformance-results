# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate independent positive-path TLS 1.3 traces and compare to Go."""
from objects import HERE, DATA, sha, u32, check, read
from pathlib import Path
import sys, json, ssl, argparse
sys.path.insert(0,str(HERE.parent/'tls-padding'))
from wire import connection

def cases(blobs):
    seed=(20261223).to_bytes(8,'big')
    ids=sorted(range(len(blobs)),key=lambda i:sha(seed+u32(i)))
    return {'original':blobs,'reverse':blobs[::-1],'shuffle':[blobs[i] for i in ids]}

def decode(stream,u):
    # The decoder receives only the decrypted stream and the public unit.
    pos=0
    while pos<len(stream):
        n=int.from_bytes(stream[pos:pos+4],'big')
        end=pos+4+n
        stop=end+(-(4+n))%u
        check(0<n<=8388608 and stop<=len(stream) and not any(stream[end:stop]),'frame')
        yield bytes(stream[pos+4:end])
        pos=stop

def test(blobs,u,passes):
    cipher,send=connection()
    buf=bytearray()
    lengths=[]
    for blob in blobs*passes:
        frame=u32(len(blob))+blob
        padded=frame+bytes((-len(frame))%u)
        for i in range(0,len(padded),u):
            size,received=send(padded[i:i+u])
            lengths.append(size)
            buf.extend(received)
    check(list(decode(buf,u))==blobs*passes,'decoded data')
    return cipher,lengths

def run(folder):
    totals=dict(connections=0,frames=0,records=0,wire_bytes=0,order_comparisons=0,static_matches=0,
                dynamic_matches=0,dynamic_splits=0)
    src=read(folder)
    report=json.loads((HERE/'go/go1.27.5.interval.json').read_text())
    records={}
    for cat in report['Catalogs']:
        name,n=cat['Name'],cat['Passes']
        orders=cases(src[name])
        check(n==1+(131072-1)//sum(4+len(b) for b in src[name]),'repetitions')
        for order,lst in orders.items():
            check(sha(b''.join(u32(len(b))+b for b in lst))==cat['OrderSHA256'][order],'input order')
        bykey={(r['Unit'],r['DynamicRecordSizingDisabled']):r for r in cat['Conditions']}
        rows=[]
        for u in sorted({x[0] for x in bykey}):
            ref=None
            for seq in orders.values():
                cipher,v=test(seq,u,n)
                if ref is None:
                    ref=v
                else:
                    check(ref==v,'order')
                    totals['order_comparisons']+=1
                totals['connections']+=1
                totals['records']+=len(v)
                totals['frames']+=n*len(seq)
                totals['wire_bytes']+=sum(v)
            hd=sha(b''.join(map(u32,ref)))
            for fixed in (True,False):
                r=bykey[u,fixed]
                same=ref==[x for x,count in r['OrderedLengthRuns'] for _ in range(count)]
                check(same==(r['TraceSHA256']==hd),'hash')
                check(same==(fixed or u<=1186),'partition')
                totals['static_matches' if fixed else ('dynamic_matches' if same else 'dynamic_splits')]+=1
            rows.append([u,len(ref),sum(ref),hd])
        records[name]=rows
    return dict(ssl=ssl.OPENSSL_VERSION,cipher=cipher,totals=totals,
                columns=['unit','records','bytes','u32be_trace_sha256'],one_trace_per_condition=records)

if __name__=='__main__':
    options=argparse.ArgumentParser()
    options.add_argument('--data',type=Path,default=DATA)
    print(json.dumps(run(options.parse_args().data),indent=2))
