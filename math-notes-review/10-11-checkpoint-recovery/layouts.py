"""Rank thresholds and the deadline cost of changes to durable layout. Python 3.11+."""
import argparse
from collections import Counter
import csv
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import sys
from statistics import median
from io import StringIO

HERE = Path(__file__).resolve().parent
GEN = {'copy': (1,2,4,1,2,4), 'xor': (1,2,4,7)}


def rank(rows):
    """Eliminate binary columns. Each row is a nonnegative integer bit set."""
    pivots = {}
    for row in rows:
        if type(row) is not int or row < 0:
            raise ValueError('expected unsigned row mask')
        while row:
            p = row.bit_length()
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def ready(rows, delays, dimension, lost=0):
    """Earliest time any lost rows can be tolerated, None if impossible."""
    if (type(dimension)!=int or dimension < 1 or type(lost)!=int or lost<0
        or len(rows)!=len(delays) or any(t<0 for t in delays)
        or any(type(x)!=int or x<0 or x>=1<<dimension for x in rows)):
        raise ValueError('invalid rows or costs')
    for t in sorted(set(delays)):
        a = [row for row,time in zip(rows,delays) if time<=t]
        if len(a)>=dimension+lost and min(
                sum((x & y).bit_count()%2 for x in a)
                for y in range(1, 1<<dimension)) > lost:
            return t
    return None


def run(n,h,b,c,r,targets=None):
    """W for each possible initial layout, positive integer durations except r>=0."""
    m = len(r)
    js = tuple(range(m) if targets is None else targets)
    if (m!=len(c) or not m or any(type(x)!=int or x<0 for x in (n,h,b,*r,*c))
        or min(c)<1 or not all(type(j)==int and 0<=j<m for j in js)):
        raise ValueError('invalid job or layout menu')
    prev = [[[0]+[f*(i+ri) for i in range(1,n+1)] for ri in r] for f in range(h+1)]
    for _ in range(b):
        new = [[[0]*(n+1) for _ in r]]
        for f in range(1,h+1):
            row = []
            for a,ra in enumerate(r):
                val = [0]+[i+ra+new[-1][a][i] for i in range(1,n+1)]
                z = [i+ra+x for i,x in enumerate(prev[f-1][a])]
                for j in js:
                    cost, after = c[j], prev[f][j]
                    u = 1
                    for i in range(2,n+1):
                        while u<i and u+after[u]<z[i]:
                            u+=1
                        if u<i:
                            val[i]=min(val[i],cost+after[u])
                        if u>1:
                            val[i]=min(val[i],cost+z[i]-u+1)
                row.append(val)
            new.append(row)
        prev = new
    return [x[n] for x in prev[h]]


def oracle(n,h,b,c,r,targets):
    """Independent elapsed time game. A write is entered only after paying."""
    @lru_cache(None)
    def tick(i,f,q,a,v=0,j=-1,left=0):
        if i==0:
            return 0
        failure = 1+r[a]+tick(i,f-1,q,a) if f else 0
        if left:
            ok = tick(i-v,f,q,j) if left==1 else tick(i,f,q,a,v,j,left-1)
            return max(1+ok, failure)
        ok = 0 if i==v+1 else tick(i,f,q,a,v+1)
        best = max(1+ok,failure)
        if v and q:
            for z in targets:
                best=min(best,tick(i,f,q-1,a,v,z,c[z]))
        return best
    return [tick(n,h,b,a)-n for a in range(len(c))]


def envelope(s,b,c,r,initial=0):
    """One failure, nonnegative integer slack s. Return capacity and one witness."""
    if (not c or len(c)!=len(r) or any(type(x)!=int or x<0 for x in (*c,*r,s,b))
        or min(c)<1 or not 0<=initial<len(c) or max(r)-min(r)>min(c)):
        raise ValueError("use the general solver outside the spread condition")
    value=s-r[initial]
    path=[]
    for w in range(2,b+2):
        cost,j=min((w*x+y,i) for i,(x,y) in enumerate(zip(c,r)))
        if cost>=s:
            break
        value+=s-cost
        path.append(j)
    if value<=0:
        return 0,[],[]
    prior=initial
    lengths=[]
    spent=0
    path.reverse()
    for j in path:
        spent+=c[j]
        lengths.append(s-spent-r[prior])
        prior=j
    lengths.append(s-spent-r[prior])
    assert min(lengths)>0 and sum(lengths)==value
    return value,path,lengths


def verify_envelope():
    count=0
    for c,r in product(product(range(1,5),repeat=2),product(range(5),repeat=2)):
        if max(r)-min(r)>min(c):
            continue
        for b in range(5):
            for s in range(0,15):
                for i in range(2):
                    val,_,_=envelope(s,b,c,r,i)
                    assert run(val,1,b,c,r)[i]<=s<run(val+1,1,b,c,r)[i]
                    count+=1
    assert run(29,1,2,(1,10),(20,0))[1]>24>=run(28,1,2,(1,10),(20,0))[1]
    try:
        envelope(24,2,(1,10),(20,0),1)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid spread")
    print(count,'one-fault capacities bracketed on both sides')


def validate():
    if not __debug__:
        raise RuntimeError("enable assertions")
    count = 0
    for g in GEN.values():
        for times in product((1,2,3),repeat=len(g)):
            for lost in (0,1,2):
                brute = next((t for t in range(1,4)
                              if all(rank(x for i,x in enumerate(g) if times[i]<=t and i not in miss)==3
                                     for miss in combinations(range(len(g)),lost))), None)
                assert brute == ready(g,times,3,lost)
                count+=1
    print(count,'rank comparisons')
    tests = 0
    for n,h,b,c,r in product(range(1,9),range(4),range(4),[(2,1),(1,3),(2,2)],[(0,3),(2,0),(2,2)]):
        for targets in [[0],[1],[0,1]]:
            z=run(n,h,b,c,r,targets)
            assert z==oracle(n,h,b,c,r,targets)
            assert 0<=max(z)-min(z)<=h*abs(r[0]-r[1])
            assert (z[0]-z[1])*(r[0]-r[1])>=0
            tests+=1
    print(tests,'two-layout games against independent slot play')


def study():
    with (HERE/'local.csv').open() as f:
        data=list(csv.DictReader(f))
    assert len(data)==144
    assert Counter((int(d['pair']),d['layout']) for d in data)==Counter(product(range(72),GEN))
    for d in data:
        i=int(d['pair'])
        assert int(d['order'])==((i+int(d['layout']=='xor'))%2)
        assert int(d['omitted'])==i%3 and int(d['verified'])==1
        assert int(d['rows'])==len(GEN[d['layout']]) and int(d['plaintext_bytes'])==786416
        for total,parts in [('save','seal code write'),('restore','read join open')]:
            assert int(d[total+'_ns'])==sum(int(d[k+'_ns']) for k in parts.split())
            assert min(int(d[k+'_ns']) for k in parts.split())>0
    buf=StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow('stat per_extra_row_slots h cap copy_save xor_save copy_load xor_load copy_only xor_only reselect'.split())
    for label,op in [('median',median),('p95',lambda a: sorted(a)[68]),('max',max)]:
        times = [[op([int(d[key+'_ns']) for d in data if d['layout']==kind]) for kind in GEN]
                 for key in ['save','restore']]
        print(label,'nanoseconds, save then restore, copy first', times)
        sav,r = [[int((x+99999.5)//100000) for x in row] for row in times]
        # One slot = 100 microseconds. Model extra serialized write cost for each row.
        for extra in [0,2,3,5,10]:
            c=[x+extra*len(g) for x,g in zip(sav,GEN.values())]
            for h,b in product((1,2,3),(2,4,6,8)):
                vals=[run(1000,h,b,c,r,t)[0] for t in ([0],[1],[0,1])]
                assert vals[-1]<=min(vals[:2])
                out.writerow([label,extra,h,b,*c,*r,*vals])
            if label=='median' and extra==3:
                certificate=envelope(273,6,c,r)
                assert certificate[0]==1000
                assert [run(1000,1,6,c,r,t)[0] for t in [[0],[1],[0,1]]]==[278,274,273]
                print('sensitivity example',certificate)
    return buf.getvalue()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    validate()
    verify_envelope()
    result=study()
    file=HERE/'policies.csv'
    if args.check:
        assert file.read_bytes()==result.encode()
    else:
        file.write_bytes(result.encode())
    print('180 layout comparisons OK')
