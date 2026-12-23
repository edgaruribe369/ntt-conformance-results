# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Pin public payloads. No trust store changes and no installation of old roots."""
from pathlib import Path
import argparse, collections, hashlib, json, ssl, re, urllib.request
from cryptography import x509

from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import ec

HERE=Path(__file__).resolve().parent

def require(condition,message):
    if not condition:raise ValueError(message)

def read_all(directory,download=False):
    files=json.loads((HERE/'sources.json').read_text())
    if download:directory.mkdir(exist_ok=True,parents=True)
    data={}
    for name,record in files.items():
        require(re.fullmatch(r'(cacert\.pem|[0-9]+\.root\.json)',name),'name')
        dest=directory/name
        if download and not dest.exists():
            require(record['url'].startswith('https://raw.githubusercontent.com/'),'source')
            with urllib.request.urlopen(record['url'],timeout=30) as response:
                body=response.read(500000)
            require(hashlib.sha256(body).hexdigest()==record['sha256'],'download hash')
            with dest.open('xb') as out:out.write(body)
        data[name]=dest.read_bytes()
        require(hashlib.sha256(data[name]).hexdigest()==record['sha256'],'local hash')
    return data

def encode(x):
    # Restricted to the JSON types in this pinned TUF archive.
    if isinstance(x,str):return '"'+x.replace('\\','\\\\').replace('"','\\"')+'"'
    if x is True:return 'true'
    if x is False:return 'false'
    if x is None:return 'null'
    if type(x) is int:return str(x)
    if isinstance(x,list):return '['+','.join(map(encode,x))+']'
    if isinstance(x,dict):return '{'+','.join(encode(k)+':'+encode(x[k]) for k in sorted(x))+'}'
    raise TypeError('outside fixture')

def authorized(doc,policy):
    content=encode(doc['signed']).encode()
    role=policy['roles']['root']
    approved=set()
    unchecked=0
    for sig in doc['signatures']:
        i=sig['keyid']
        if i not in role['keyids']:continue
        key=policy['keys'][i]
        require(key['scheme']=='ecdsa-sha2-nistp256','unexpected key scheme')
        s=key['keyval']['public']
        if s.startswith('-----BEGIN'):
            pk=serialization.load_pem_public_key(s.encode())
        else:
            pk=ec.EllipticCurvePublicKey.from_encoded_point(ec.SECP256R1(),bytes.fromhex(s))
        require(isinstance(pk.curve,ec.SECP256R1),'curve')
        if not sig['sig']:
            unchecked+=1
            continue

        pk.verify(bytes.fromhex(sig['sig']),content,ec.ECDSA(hashes.SHA256()))
        approved.add(i)
    require(len(approved)>=role['threshold']>0,'threshold')
    return dict(threshold=role['threshold'],valid=len(approved),empty_fields=unchecked)

def corpus(folder,download=False):
    records=read_all(folder,download)
    pems=re.findall(rb'-----BEGIN CERTIFICATE-----.*?-----END CERTIFICATE-----',records['cacert.pem'],re.S)
    raw=[ssl.PEM_cert_to_DER_cert(p.decode('ascii')) for p in pems]
    require(len(set(raw))==len(raw)==113,'certificate inventory')
    counts=collections.Counter()
    checked=legacy=0
    dates=[]
    for payload in raw:
        cert=x509.load_der_x509_certificate(payload)
        dates.append(cert.not_valid_before_utc.isoformat())
        name=cert.signature_hash_algorithm.name
        counts[name]+=1
        if name=='sha1':
            legacy+=1
            continue
        cert.verify_directly_issued_by(cert)
        checked+=1
    roots=[records[f'{j}.root.json'] for j in range(1,17)]
    previous=None
    historic=[]
    for j,payload in enumerate(roots,1):
        doc=json.loads(payload)
        signed=doc['signed']
        require(signed['_type'].lower()=='root' and signed['version']==j,'ordered history')
        own=authorized(doc,signed)
        prior=authorized(doc,previous) if previous else None
        historic.append(dict(version=j,own_role=own,previous_role=prior))
        previous=signed
    groups={'certifi':raw,'sigstore':roots}
    return groups,dict(scope='Public artifact inventory. Offline mathematical signature checks only. No current validity, root trust or freshness decision.',lengths={k:list(map(len,v)) for k,v in groups.items()},start_dates=dates,self_checked=checked,legacy_included_unchecked=legacy,signature_hash_counts=dict(counts),historical_role_checks=historic)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,default=HERE/'data')
    ap.add_argument('--download',action='store_true',help='fetch only missing pinned public files')
    opt=ap.parse_args()
    print(json.dumps(corpus(opt.data,opt.download)[1],indent=2))
