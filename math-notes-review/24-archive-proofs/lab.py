"""Create a fresh signed test checkpoint. Persist counts and versions only."""
import sys
import json
import platform
import subprocess
import cryptography
from cryptography.hazmat.primitives.asymmetric import ec
from cryptography.hazmat.primitives import hashes, serialization as fmt
from study import ROOT, N, LABEL, manifest, digest_index, layouts, ranges, batches, helpers, table


def run():
    records = manifest()
    digest = digest_index(records)
    root = digest(0,N)
    msg = LABEL+N.to_bytes(8,'big')+root
    key = ec.generate_private_key(ec.SECP256R1())
    public = key.public_key()
    sig = key.sign(msg,ec.ECDSA(hashes.SHA256()))
    public.verify(sig,msg,ec.ECDSA(hashes.SHA256()))
    job = dict(public=public.public_bytes(fmt.Encoding.PEM,
               fmt.PublicFormat.SubjectPublicKeyInfo).decode('ascii'),
               signature=sig.hex(), root=root.hex(), records=[x.hex() for x in records],layouts=[])
    rows = []
    for name, sizes in layouts().items():
        data = dict(widths=sizes,anchors=[digest(i,n).hex() for i,n in ranges(sizes)],cases=[])
        for kind,j,ids in batches(sizes):
            proof = [digest(i,n).hex() for i,n in helpers(sizes,ids)]
            data['cases'].append((ids,proof))
            rows.append((name, kind, j, len(ids), 32*len(proof)))
        job['layouts'].append(data)
    result = subprocess.run(['node',str(ROOT/'verify.cjs')], input=json.dumps(job),
                             text=True,stdout=subprocess.PIPE,check=True)
    consumed = list(map(int,result.stdout.splitlines()))
    if consumed != [row[-1] for row in rows]:
        raise ValueError('Node consumption mismatch')
    print('Node verified',len(rows),'batches,',sum(x[-2] for x in rows),
          'requested records and',sum(consumed),'helper bytes')
    evidence = table([('layout','workload','case','records','helper_bytes'),*rows])
    versions = dict(root=root.hex(), python=platform.python_version(),
                    cryptography=cryptography.__version__,
                    node=subprocess.check_output(['node','-v'],text=True).strip())
    if sys.argv[1:] == ['--write']:
        (ROOT/'observations.csv').write_text(evidence)
        (ROOT/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')
    elif sys.argv[1:] or evidence != (ROOT/'observations.csv').read_text():
        raise ValueError('unexpected arguments or different evidence')
    print(versions)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    run()
