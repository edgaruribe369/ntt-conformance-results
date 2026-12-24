"""Fresh local Ed25519 fixture. Emit only test parameters, outcomes and versions."""
import argparse
import base64
import csv
import json
from pathlib import Path
import platform
import subprocess

import cryptography
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import (Encoding, PublicFormat,
                                                       load_pem_public_key)
from fixtures import N,schedule


def run(out):
    secret=[Ed25519PrivateKey.generate() for _ in range(12)]
    old=[k.public_key() for k in secret]
    pub=[p.public_bytes(Encoding.PEM,PublicFormat.SubjectPublicKeyInfo).decode('ascii') for p in old]
    batch=[]
    rows=[]
    for c in range(N):
        for j,(g,i,e,t) in enumerate(schedule(c)):
            msg=f'APPROVE|DEMO22-v1|{c}|{j}|{g}|{i}|{e}|{t}'
            sig=base64.b64encode(secret[i].sign(msg.encode('ascii'))).decode('ascii') if e==0 else ''
            batch.append([i,e,msg,sig])
            rows.append([c,j,g,i,e,t])
    answer=subprocess.run(['node',str(Path(__file__).with_name('node.cjs'))],
                          input=json.dumps(dict(batch=batch,old=pub)),text=True,
                          capture_output=True,check=True)
    data=json.loads(answer.stdout)
    new=[load_pem_public_key(p.encode('ascii')) for p in data['pub']]
    if len(new)!=12 or len(data['checked'])!=len(batch):
        raise ValueError('incomplete batch')
    for (i,e,msg,sig),response in zip(batch,data['checked']):
        if e==0 and response!=sig:
            raise ValueError('signature changed')
        (new if e else old)[i].verify(base64.b64decode(response,validate=True),msg.encode('ascii'))
    versions=dict(python=platform.python_version(),system=platform.system(),
                  cryptography=cryptography.__version__,node=data['node'],node_openssl=data['openssl'])
    out.mkdir()
    (out/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')
    with (out/'observations.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['change','slot','group','principal','epoch','stamp','py_ok','node_ok'])
        writer.writerows(row+[1,1] for row in rows)
    print(versions,len(rows),'signatures,',2*len(rows),'verifications')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path,help='new output directory')
    run(cli.parse_args().out)

