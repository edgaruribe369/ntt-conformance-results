# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Collect pinned public artifacts for the TLS replay. No trust-store changes."""
import argparse, base64, hashlib, json, re, ssl, urllib.request
from pathlib import Path
HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
START = '26dfcbc8f7a98f578170d9307cdc08ec7e248e7d'
ENDPOINT = 'https://api.github.com/repos/sigstore/sigstore-python/commits?sha='+START+'&per_page=100'
CERT = json.loads((HERE.parent/'record-order'/'sources.json').read_text())['cacert.pem']
PIN = json.loads((HERE/'commits.json').read_text())

def check(condition, why):
    if not condition:
        raise ValueError(why)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def u32(n):
    return n.to_bytes(4,'big')

def pack(rows):
    index={x['sha']:x['commit']['verification'] for x in rows}
    check(len(rows)==len(index)==len(PIN)==100 and PIN[0]['commit']==START,'unexpected inventory')
    out=[]
    for pin in PIN:
        v=index[pin['commit']]
        check(v['verified'] is True and v['reason']=='valid','status changed')
        p=v['payload'].encode('utf-8')
        b=u32(len(p))+p+v['signature'].encode('utf-8')
        check(sha(b)==pin['sha256'] and len(b)==pin['length'],'commit representation changed')
        out.append(base64.b64encode(b)+b'\n')
    return b''.join(out)

def download(folder):
    folder.mkdir(exist_ok=True,parents=True)
    for dest,url in [(folder/'cacert.pem',CERT['url']),(folder/'other.txt',ENDPOINT)]:
        if dest.exists():
            continue
        req=urllib.request.Request(url,headers={'User-Agent':'record-sizing-replay'})
        with urllib.request.urlopen(req,timeout=60) as r:
            remote=r.read(4000000)
        if dest.name=='cacert.pem':
            check(sha(remote)==CERT['sha256'],'bundle hash')
            data=remote
        else:
            data=pack(json.loads(remote))
        with dest.open('xb') as out:
            out.write(data)

def read(folder):
    pem=(folder/'cacert.pem').read_bytes()
    check(sha(pem)==CERT['sha256'],'certifi digest')
    certs=[ssl.PEM_cert_to_DER_cert(x.decode('ascii')) for x in
           re.findall(b'-----BEGIN CERTIFICATE-----.*?-----END CERTIFICATE-----',pem,re.S)]
    commits=[base64.b64decode(x,validate=True) for x in (folder/'other.txt').read_bytes().splitlines()]
    check(len(set(certs))==len(certs)==113 and len(commits)==len(set(commits))==len(PIN)==100,'catalog')
    check(all(sha(b)==p['sha256'] and len(b)==p['length'] for b,p in zip(commits,PIN)),'commit digests')
    return {'certifi':certs,'sigstore-python':commits}

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--data',default=DATA,type=Path)
    a.add_argument('--download',action='store_true')
    opt=a.parse_args()
    if opt.download:
        download(opt.data)
    for name,objects in read(opt.data).items():
        print(name,len(objects),sum(map(len,objects)))
