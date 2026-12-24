"""Exact ranks and linear summaries for per-query encrypted chunk reuse."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import accumulate
import json
from pathlib import Path


def intervals(n,m):
    return [(a,b) for a in range(n) for b in range(a+1,min(n,a+m)+1)]


def rank(n,m,k):
    if not (1 <= m <= n and 1 <= k <= n <= k*m):
        raise ValueError('require 1 <= M <= n and k <= n <= k M')
    ceil = lambda x:(x+m-1)//m
    points = [x for x in range(n+1) if ceil(x)+ceil(n-x)<=k]
    edges = [(a,b) for a,b in intervals(n,m) if
             ceil(a)+ceil(n-b) <= k-1 <= a+(n-b)]
    if k <= 2 or n == k or n > (k-1)*m:
        c = 0
    elif k == 3:
        c = max(0,min(m,n-2)-max(2,n-m)+1)
    else:
        c = 1
    r = len(edges)-len(points)+2-c
    return dict(intervals=len(edges),positions=len(points),increments=c,prices=r,choice=r-1)


def pages(files,n):
    """SQLite trace export. Independently number queries in each file."""
    for filename in files:
        groups = defaultdict(set)
        with Path(filename).open(newline='') as f:
            reader = csv.DictReader(f)
            if reader.fieldnames != ['query','start','end']:
                raise ValueError('expected query,start,end')
            for r in reader:
                a,b = int(r['start']),int(r['end'])
                if not 0 <= a < b <= n or not r['query'] or None in r:
                    raise ValueError('invalid interval or query')
                groups[r['query']].update(range(a,b))
        if not groups:
            raise ValueError('empty input')
        yield from groups.values()


def hits(n,m,groups):
    # Record accessed positions and consecutive pairs in the sorted distinct set.
    singles,pairs = Counter(),Counter()
    for group in groups:
        ids=sorted(set(group))
        if not ids or ids[0]<0 or ids[-1]>=n:
            raise ValueError('invalid page set')
        singles.update(ids)
        pairs.update((i,j) for i,j in zip(ids,ids[1:]) if j-i<m)
    out = {}
    for a,b in sorted(intervals(n,m),key=lambda z:z[1]-z[0]):
        if b==a+1:
            out[a,b] = singles[a]
        else:
            out[a,b] = out[a,b-1] + out[a+1,b] - out.get((a+1,b-1),0) - pairs[a,b-1]
    return out


def prices(n,m,p,h,groups):
    if not (1 < m <= n and p>0 and h>=0):
        raise ValueError('require 1 < M <= n, p > 0 and h >= 0')
    traffic = hits(n,m,groups)
    return {r:((r[1]-r[0])*p+h)*count for r,count in traffic.items()}


def summarize(costs,n,m,k,mode):
    """The optimality certificate for dimension requires all intervals usable and c=1."""
    rank(n,m,k)
    if m<2 or mode not in ('choice','prices','transfer'):
        raise ValueError('invalid width or mode')
    base = list(accumulate((costs[a,a+1] for a in range(n)),initial=0))
    gamma = costs[0,2]-base[2]
    values = [costs[a,b]-(base[b]-base[a])-(b-a-1)*gamma
              for a,b in intervals(n,m) if b-a>1 and (a,b)!=(0,2)]
    report = dict(schema='layout-rank-v1',n=n,m=m,k=k,mode=mode,values=values)
    if mode!='choice':
        report['anchor'] = base[n]+(n-k)*gamma
    if mode=='transfer':
        report['slope'] = gamma
    return report


def unpack(data,k):
    if data.get('schema')!='layout-rank-v1':
        raise ValueError('unknown schema')
    n,m,old,mode = (data[a] for a in ('n','m','k','mode'))
    if mode not in ('choice','prices','transfer') or m<2:
        raise ValueError('invalid mode or width')
    rank(n,m,old)
    rank(n,m,k)
    values = data['values']
    keys = [(a,b) for a,b in intervals(n,m) if b-a>1 and (a,b)!=(0,2)]
    if len(keys)!=len(values) or any(type(v)!=int for v in values):
        raise ValueError('malformed coefficients')
    weights = dict.fromkeys(intervals(n,m),0)
    weights.update(zip(keys,values))
    anchor = None
    if mode!='choice' and (k==old or mode=='transfer'):
        anchor = data['anchor']
        if type(anchor)!=int:
            raise ValueError('invalid anchor')
        if k!=old:
            if type(data['slope'])!=int:
                raise ValueError('invalid slope')
            anchor += (old-k)*data['slope']
    return weights,anchor


def minimize(weights,n,m,k):
    rank(n,m,k)
    prev = {0:(0,())}
    for j in range(1,k+1):
        nxt = {}
        for a,(value,widths) in prev.items():
            for b in range(max(a+1,n-(k-j)*m),min(a+m,n-k+j)+1):
                candidate = value+weights[a,b], widths+(b-a,)
                if b not in nxt or candidate<nxt[b]:
                    nxt[b] = candidate
        prev = nxt
    return prev[n]


def choose(data,k):
    n,m = data['n'],data['m']
    weights,anchor = unpack(data,k)
    value,widths = minimize(weights,n,m,k)
    return dict(widths=widths,bytes=None if anchor is None else value+anchor)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='task',required=True)
    for name in ['rank','summarize']:
        a=sub.add_parser(name)
        a.add_argument('n',type=int)
        a.add_argument('max_width',type=int)
        a.add_argument('chunks',type=int)
        if name=='summarize':
            a.add_argument('mode',choices=['choice','prices','transfer'])
            a.add_argument('files',type=Path,nargs='+')
            a.add_argument('--page-bytes',type=int,default=4096)
            a.add_argument('--tag-bytes',type=int,default=16)
    a=sub.add_parser('choose')
    a.add_argument('report',type=Path)
    a.add_argument('chunks',type=int)
    r=ap.parse_args()
    if r.task=='choose':
        out=choose(json.loads(r.report.read_text()),r.chunks)
    elif r.task=='rank':
        out=rank(r.n,r.max_width,r.chunks)
    else:
        cost=prices(r.n,r.max_width,r.page_bytes,r.tag_bytes,pages(r.files,r.n))
        out=summarize(cost,r.n,r.max_width,r.chunks,r.mode)
    print(json.dumps(out))


if __name__=='__main__':
    main()
