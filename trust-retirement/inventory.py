# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Classify declared service time windows, without making trust decisions."""
import argparse,hashlib,json
from pathlib import Path
from datetime import datetime
from urllib.request import urlopen
HERE=Path(__file__).resolve().parent
CATEGORIES=['tlogs','ctlogs','certificateAuthorities','timestampAuthorities']

def read(row,cache,download=False):
    file=cache/(row['ref']+'.json')
    if not file.exists() and download:
        url='https://raw.githubusercontent.com/{repo}/{ref}/{path}'.format(**row)
        with urlopen(url,timeout=45) as req:
            content=req.read(2000000)
    else:
        content=file.read_bytes()
    if hashlib.sha256(content).hexdigest()!=row['sha256']:
        raise ValueError('unexpected input digest')
    if not file.exists():
        cache.mkdir(exist_ok=True,parents=True)
        with file.open('xb') as f:
            f.write(content)
    return content

def extract(row,content):
    obj=json.loads(content)
    items=[]
    for k in CATEGORIES:
        for e in obj.get(k,[]):
            window=e.get('publicKey',e)['validFor']
            items.append([k,window['start'],window.get('end')])
    return dict(repo=row['repo'],ref=row['ref'],at=row['at'],windows=items)

def classify(item,at=None):
    t=datetime.fromisoformat(at or item['at'])
    counts=[0,0,0]
    for category,start,end in item['windows']:
        lo=datetime.fromisoformat(start)
        hi=datetime.fromisoformat(end) if end else None
        if hi and hi<lo:
            raise ValueError('invalid range')
        idx=0 if hi and t>hi else (1 if t<lo else 2)
        counts[idx]+=1
    return counts

def summary(items):
    result={'columns':['ended','future','within']}
    for repo in sorted({a['repo'] for a in items}):
        rows=[a for a in items if a['repo']==repo]
        measures=[classify(a) for a in rows]
        result[repo]=dict(revisions=len(rows),totals=list(map(sum,zip(*measures))),
          revisions_with_ended=sum(m[0]>0 for m in measures),
          revisions_with_future=sum(m[1]>0 for m in measures),
          latest_as_of_2026_12_23=classify(max(rows,key=lambda a:a['at']),'2026-12-23T00:00:00Z'))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path)
    p.add_argument('--download',action='store_true')
    opt=p.parse_args()
    if opt.download and not opt.inputs:
        p.error('specify a cache folder with --inputs')
    data=json.loads((HERE/'windows.json').read_text())
    if opt.inputs:
        manifest=json.loads((HERE/'manifest.json').read_text())
        if data!=[extract(a,read(a,opt.inputs,opt.download)) for a in manifest]:
            raise ValueError('window mismatch')
    print(json.dumps(summary(data),indent=2))
