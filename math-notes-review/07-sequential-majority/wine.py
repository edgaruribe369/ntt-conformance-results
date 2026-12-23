"""Finite hard-vote experiment on UCI Wine. No third-party dependencies.

--check uses the released fold and class histogram. --source FILE refits all
trees and also verifies that histogram. See WINE.md for attribution and URL.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from pathlib import Path
import random
from majority import Problem, evaluate

HERE=Path(__file__).resolve().parent
DIGEST='10e8a802908b34f86e5da8ce962f3c806694bc98450a18f61851af59f324bede'
N=127


def source(path):
    raw=Path(path).read_bytes().replace(b'\r\n',b'\n').rstrip(b'\n')+b'\n'
    if sha256(raw).hexdigest()!=DIGEST:
        raise ValueError('Expected the pinned 178-row Wine CSV. See WINE.md.')
    f=csv.reader(StringIO(raw.decode('ascii')))
    assert next(f)==['178','13','class_0','class_1','class_2']
    seen=Counter()
    rows=[]
    for row in f:
        label=int(row[-1])
        values=tuple(Decimal(s)*1000000 for s in row[:-1])
        assert len(values)==13 and all(x==int(x) for x in values)
        rows.append((tuple(map(int,values)),int(label==1),seen[label]%5))
        seen[label]+=1
    assert seen=={0:59,1:71,2:48}
    return rows


def tree(data,depth,rng):
    """Random feature subsets, deterministic minimum-Gini split and tie rule."""
    ones=sum(y for x,y in data)
    n=len(data)
    leaf=int(ones*2>n)
    if depth==0 or ones in (0,n):
        return leaf
    best=None
    for j in rng.sample(range(13),2):
        order=sorted((x[j],y) for x,y in data)
        left=0
        for i in range(1,n):
            u,v=order[i-1]
            left+=v
            if u==order[i][0] or min(i,n-i)<3:
                continue
            right=ones-left
            # half of total weighted Gini, before division by n
            score=F(left*(i-left),i)+F(right*(n-i-right),n-i)
            key=(score,j,u)
            if best is None or key<best:
                best=key
    if best is None:
        return leaf
    _,j,u=best
    l=[row for row in data if row[0][j]<=u]
    h=[row for row in data if row[0][j]>u]
    return (j,u,tree(l,depth-1,rng),tree(h,depth-1,rng))


def predict(model,x):
    while isinstance(model,tuple):
        j,u,left,right=model
        model=left if x[j]<=u else right
    return model


def fit(rows):
    counts=Counter()
    for held in range(5):
        train=[(x,y) for x,y,f in rows if f!=held]
        test=[(x,y) for x,y,f in rows if f==held]
        assert len(train)+len(test)==178
        rng=random.Random(20261223+held)
        forest=[tree(rng.sample(train,48),2,rng) for _ in range(N)]
        for x,y in test:
            ones=sum(predict(model,x) for model in forest)
            counts[held,y,ones]+=1
    return counts


def summary(hist):
    assert sum(hist.values())==178
    assert sum(v*y for (fold,y,k),v in hist.items())==71
    assert all(0<=k<=N and y in (0,1) and 0<=h<5 and v>=1
               for (h,y,k),v in hist.items())
    base=sum(v for (fold,y,k),v in hist.items() if (2*k>N)!=y)
    seen=sorted({abs(2*k-N) for h,y,k in hist})
    for d in (1,7,15,31,47,63):
        prob=Problem(N,d)
        for target in (F(0),F(1,1000),F(1,100),F(1,20)):
            rule=prob.design(target)
            losses={}
            for u in seen:
                a=evaluate(N,u,rule.early.threshold)
                b=evaluate(N,u,rule.late.threshold)
                losses[u]=tuple(rule.mix(a[j],b[j]) for j in (0,1))
                if u>=d:
                    assert losses[u][0]<=target
            err,reads,truth,outside,inside=F(0),F(0),F(0),0,F(0)
            for (fold,y,k),v in hist.items():
                u=abs(2*k-N)
                q,t=losses[u]
                err+=q*v
                reads+=t*v
                truth+=v*(1-q if (2*k>N)!=y else q)
                if u<d:
                    outside+=v
                else:
                    inside+=q*v
            assert abs(truth-base)<=err
            worst=max(x[0] for x in losses.values())
            yield [d,str(target),outside,base,*(format(float(x),'.12g') for x in
                   (err/178,inside/(178-outside),reads/178,truth/178,worst))]


def table(header,rows):
    s=StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow(header.split())
    w.writerows(rows)
    return s.getvalue().encode('ascii')


def write_or_check(name,raw,check):
    p=HERE/name
    if check:
        assert p.read_bytes()==raw,name
    else:
        p.write_bytes(raw)


def run(path,check):
    if path:
        hist=fit(source(path))
        write_or_check('votes.csv',table('fold label ones cases',
                       ((*k,v) for k,v in sorted(hist.items()))),check)
    else:
        with (HERE/'votes.csv').open(encoding='ascii') as f:
            data=csv.reader(f)
            assert next(data)==['fold','label','ones','cases']
            hist={(int(h),int(y),int(k)):int(v) for h,y,k,v in data}
    results=table('promise target outside full_vote_mistakes disagreement in_promise_disagreement mean_reads expected_label_error max_disagreement',summary(hist))
    write_or_check('wine.csv',results,check)
    print('Checked' if check else 'Wrote',len(hist),'held-out vote counts and 24 policy scenarios')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path)
    ap.add_argument('--check',action='store_true')
    args=ap.parse_args()
    run(args.source,args.check)
