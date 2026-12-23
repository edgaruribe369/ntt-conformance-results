# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reproduce the aggregate inventory on pinned, historical source files only."""
import argparse, base64, hashlib, json, re, warnings
from pathlib import Path
from urllib.request import urlopen
from cryptography import x509
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat

HERE = Path(__file__).resolve().parent
SOURCES = ('certifi', 'node', 'pip')
FIELDS = ('der', 'spki')
START = '2019-01-01T00:00:00Z'
STOP = '2026-12-22T00:00:00Z'

def sha(b):
    return hashlib.sha256(b).hexdigest()

def bundle(data, source):
    if source == 'node':
        data = b''.join(re.findall(rb'"([^"\r\n]*)"', data)).replace(br'\n', b'\n')
    matches = re.findall(rb'-----BEGIN CERTIFICATE-----\s*(.*?)\s*-----END CERTIFICATE-----',data,re.S)
    if len(matches) != data.count(b'-----BEGIN CERTIFICATE-----') or len(matches)<75:
        raise ValueError('PEM framing')
    ders=[base64.b64decode(b''.join(m.split()),validate=True) for m in matches]
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='.*serial number.*')
        def spki(der):
            cert=x509.load_der_x509_certificate(der)
            return cert.public_key().public_bytes(Encoding.DER,PublicFormat.SubjectPublicKeyInfo)
        keys=[spki(d) for d in ders]
    return len(ders),{'der':set(map(sha,ders)),'spki':set(map(sha,keys))}

def build(rows, folder, download=False):
    seen=set()
    history=[]
    for a in sorted(rows,key=lambda a:(a['date'],a['source'])):
        c=a['commit']
        if a['source'] not in SOURCES or c in seen or not re.fullmatch('[a-f0-9]{40}',c):
            raise ValueError('unexpected input')
        seen.add(c)
        p=folder/c
        if not p.is_file() and download:
            url='https://raw.githubusercontent.com/{repo}/{commit}/{path}'.format(**a)
            with urlopen(url,timeout=45) as r:
                body=r.read(1500000)
            if sha(body)!=a['sha256']:
                raise ValueError('download checksum')
            folder.mkdir(parents=True,exist_ok=True)
            with p.open('xb') as f:
                f.write(body)
        data=p.read_bytes()
        if sha(data)!=a['sha256']:
            raise ValueError('source checksum')
        count,items=bundle(data,a['source'])
        history.append((a,count,items))
    return history

def compact(history,field):
    all_ids=sorted(set().union(*(row[field] for _,_,row in history)))
    encode={h:i for i,h in enumerate(all_ids)}
    state={}
    initial={}
    events=[]
    for a,n,ids in history:
        s=a['source']
        new={encode[h] for h in ids[field]}
        if a['date']<START:
            if s in state:raise ValueError('two baselines')
            initial[s]=sorted(new)
        else:
            if len(initial)!=3 or a['date']>=STOP:raise ValueError('bad dates')
            events.append([a['date'],s,sorted(new-state[s]),sorted(state[s]-new)])
        state[s]=new
    return dict(n=len(all_ids),initial=initial,events=events)

def reproduce(history):
    return {f:compact(history,f) for f in FIELDS}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--download',action='store_true')
    args=parser.parse_args()
    history=build(json.loads((HERE/'manifest.json').read_text()),args.directory,args.download)
    result=reproduce(history)
    if result!=json.loads((HERE/'history.json').read_text()):
        raise ValueError('inventory differs')
    print('PASS',len(history),'historical files. DER and SPKI streams reproduced.')
