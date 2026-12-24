"""Sign the frozen public manifest and cross-verify every maximizing batch."""
import argparse
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
import cryptography
from cryptography.hazmat.primitives.asymmetric import ec
from cryptography.hazmat.primitives import hashes, serialization
from study import ROOT, N, manifest, left, blocks, jobs, table


def run(out):
    records = manifest()
    @cache
    def digest(i,w):
        if w==1:
            return sha256(b'\x00'+records[i]).digest()
        a = left(w)
        return sha256(b'\x01'+digest(i,a)+digest(i+a,w-a)).digest()
    root = digest(0,N)
    msg = b'ArchiveLab-v1\0'+N.to_bytes(8,'big')+root
    key = ec.generate_private_key(ec.SECP256R1())
    sig = key.sign(msg,ec.ECDSA(hashes.SHA256()))
    pub = key.public_key()
    pub.verify(sig,msg,ec.ECDSA(hashes.SHA256()))
    body = dict(root=root.hex(),signature=sig.hex(),records=[r.hex() for r in records],
                public=pub.public_bytes(serialization.Encoding.PEM,
                serialization.PublicFormat.SubjectPublicKeyInfo).decode('ascii'),layouts=[])
    prev = None
    rows = []
    for name,widths,k,ids,proof in jobs():
        if name!=prev:
            body['layouts'].append(dict(widths=widths,cases=[],
                anchors=[digest(i,w).hex() for i,w in blocks(widths)]))
            prev = name
        body['layouts'][-1]['cases'].append((ids,[digest(i,w).hex() for i,w in proof]))
        rows.append((name,len(widths),k,len(proof)*32))
    result = subprocess.run(['node',str(ROOT/'verify.cjs')],input=json.dumps(body),
                            check=True,text=True,stdout=subprocess.PIPE)
    observed = list(map(int,result.stdout.splitlines()))
    if observed != [r[-1] for r in rows]:
        raise ValueError('helper counts disagree')
    versions = dict(root=root.hex(),python=platform.python_version(),
                    cryptography=cryptography.__version__,
                    node=subprocess.check_output(['node','-v'],text=True).strip())
    out.mkdir()
    (out/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')
    (out/'observations.csv').write_text(table([('layout','slots','records','helper_bytes'),*rows]))
    print(len(rows),'verified batches,',sum(r[2] for r in rows),'records,',
          sum(observed),'helper bytes',versions)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    run(parser.parse_args().out)
