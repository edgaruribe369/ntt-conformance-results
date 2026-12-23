# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Positive interoperation checks on local test records, not a signing protocol."""
from pathlib import Path
import json, subprocess, tempfile
from cryptography.hazmat.primitives.asymmetric import ed25519,mldsa
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat
from cryptography.hazmat.backends.openssl.backend import backend
import cryptography
from policy import EXAMPLES, plan, verify_plan, check, examples
from inventory import HERE

def run():
    inputs=json.loads((HERE/'manifest.json').read_text())
    measurements=examples()
    rows={}
    keys=[(ed25519.Ed25519PrivateKey.generate(),mldsa.MLDSA65PrivateKey.generate()) for _ in range(5)]
    # Test reports never carry service authority. Key pairs are new on every run.
    with tempfile.TemporaryDirectory(dir='.') as directory:
        path=Path(directory)
        for i,seat in enumerate(keys):
            for j,sk in enumerate(seat):
                (path/f'{i}-{j}.pem').write_bytes(sk.public_key().public_bytes(
                    Encoding.PEM,PublicFormat.SubjectPublicKeyInfo))
        for label,(profile,f) in EXAMPLES.items():
            c=set(range(5)) if label!='pq_only' else set()
            X,Y=plan(c,set(range(5)),profile,f)
            check(verify_plan(X,Y,profile,f))
            counts=[0,0]
            n=0
            for row in inputs:
                msg=json.dumps({'purpose':'local archive measurement only','ref':row['ref'],
                  'repo':row['repo'],'digest':row['sha256'],'profile':label},
                  sort_keys=True,separators=(',',':')).encode('ascii')
                (path/'record').write_bytes(msg)
                size=0
                for j,subset in enumerate([X,Y]):
                    for i in sorted(subset):
                        sk=keys[i][j]
                        sig=sk.sign(msg)
                        sk.public_key().verify(sig,msg)
                        (path/'local.sig').write_bytes(sig)
                        subprocess.run(['openssl','pkeyutl','-verify','-pubin','-inkey',
                           str(path/f'{i}-{j}.pem'),'-sigfile',str(path/'local.sig'),
                           '-rawin','-in',str(path/'record')],check=True,stdout=subprocess.DEVNULL)
                        counts[j]+=1
                        size+=len(sig)
                check(size==measurements[label]['plan']['bytes'])
                n+=size
            rows[label]=dict(reports=len(inputs),ed25519=counts[0],ml_dsa_65=counts[1],signature_bytes=n)
    return dict(cryptography=cryptography.__version__,backend=backend.openssl_version_text(),
        cli=subprocess.check_output(['openssl','version'],text=True).strip(),
        results=rows,per_verifier=sum(r['ed25519']+r['ml_dsa_65'] for r in rows.values()))
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
