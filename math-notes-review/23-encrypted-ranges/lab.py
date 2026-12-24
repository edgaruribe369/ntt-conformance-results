"""Run local PyCA AESGCM with fresh synthetic files on a POSIX system."""
from itertools import accumulate
from pathlib import Path
from tempfile import TemporaryFile
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
import cryptography
import argparse
import csv
import json
import os
import platform
import struct
from study import N,P,H,TRACES,designs,metrics
from planner import limit

SCAN=[(a,b) for a in range(N) for b in range(a+1,N+1)]


def exercise(layout):
    # One key per immutable file, one seal per distinct chunk position.
    message=os.urandom(P*N)
    aead=AESGCM(AESGCM.generate_key(bit_length=256))
    cuts=tuple(accumulate(layout,initial=0))
    manifest=(b'RANGE-23-v1'+os.urandom(16)+struct.pack('>III',P,N,len(layout))+
              b''.join(struct.pack('>I',x) for x in cuts))
    chunks=[]
    with TemporaryFile() as f:
        for i,(x,y) in enumerate(zip(cuts,cuts[1:])):
            nonce=i.to_bytes(12,'big')
            aad=manifest+struct.pack('>III',i,x,y)
            ciphertext=aead.encrypt(nonce,message[P*x:P*y],aad)
            assert len(ciphertext)==P*(y-x)+H
            chunks.append((x,y,f.tell(),len(ciphertext),nonce,aad))
            if f.write(ciphertext)!=len(ciphertext):
                raise IOError('short write')
        f.flush()

        def read(a,b):
            pieces=[]
            inputs=opens=0
            for x,y,pos,size,nonce,aad in chunks:
                if y<=a or b<=x:
                    continue
                record=os.pread(f.fileno(),size,pos)
                if len(record)!=size:
                    raise IOError('short read')
                plain=aead.decrypt(nonce,record,aad)
                pieces.append(plain[P*(max(a,x)-x):P*(min(b,y)-x)])
                inputs+=len(record)
                opens+=1
            # No output until every contributing chunk has authenticated.
            return b''.join(pieces),inputs,opens

        for tag,trace in {**TRACES,'scan':SCAN}.items():
            inputs=returned=opens=worst=exact=0
            for a,b in trace:
                result,size,ops=read(a,b)
                if result!=message[a*P:b*P]:
                    raise ValueError("returned bytes differ")
                inputs+=size
                opens+=ops
                returned+=len(result)
                worst=max(worst,size-len(result))
                exact+=1
            assert (inputs,returned,opens,worst)==metrics(layout,trace)
            if tag=='scan':
                assert worst==limit(layout,P,H)
            yield tag,len(trace),inputs,returned,opens,worst,exact


def main():
    if not __debug__:
        raise RuntimeError('enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,help='new output directory')
    path=parser.parse_args().output
    path.mkdir()
    out=[]
    for name,layout in designs().items():
        for row in exercise(layout):
            out.append((name,*row))
        print(name,row)
    with (path/'reads.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['design','trace','requests','input_bytes','returned_bytes',
                    'opens','observed_max_extra','exact'])
        w.writerows(out)
    (path/'versions.json').write_text(json.dumps({
        'python':platform.python_version(),'cryptography':cryptography.__version__,
        'os':platform.system(),'macos':platform.mac_ver()[0],
        'machine':platform.machine()},indent=2)+'\n')


if __name__=='__main__':
    main()

