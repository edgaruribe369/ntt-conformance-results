"""Offline checks. Independent enumeration knows no formula for grants or response."""
import csv
from itertools import product, combinations
from math import comb
from io import StringIO
from pathlib import Path
from planner import plan, respond
from messages import code, encode
from cases import FIELDS, campaign, recourse

BASE = Path(__file__).resolve().parent


def direct():
    lists = worlds = instances = 0
    for m in range(1,5):
        for n in range(1,6):
            for h in range(m+1):
                wanted = plan(m,n,h)
                best = 10**10
                instances += 1
                groups = {}
                for a,b in product(range(1,1<<m),repeat=2):
                    if not a & b:
                        continue
                    for late in range(1<<m):
                        if late.bit_count() > h:
                            continue
                        r = ''.join('?' if late>>i&1 else '+' if a>>i&1 else '-' for i in range(m))
                        groups.setdefault(r,[]).append((a,b))
                        worlds += 1
                # For a given first vector the possible second-vector costs are
                # searched by enumerating all second grants in small dimensions.
                # Larger dimensions use necessary individual lower bounds and
                # verify them against every feasible joint state.
                for x in product(range(1,n+1),repeat=m):
                    lists += 1
                    gain = [sum(v for i,v in enumerate(x) if mask>>i&1) for mask in range(1<<m)]
                    maximum = 0
                    for report,states in groups.items():
                        y = [0]*m
                        for a,b in states:
                            if b.bit_count()==1:
                                j = b.bit_length()-1
                                y[j] = max(y[j],n-gain[a])
                        assert respond(x,n,report) == y
                        if m <= 2:
                            assert sum(y)==min(sum(v) for v in product(range(n+1),repeat=m)
                                if all(gain[a]+sum(r for i,r in enumerate(v) if b>>i&1)>=n
                                       for a,b in states))
                        else:
                            gy = [sum(v for i,v in enumerate(y) if j>>i&1) for j in range(1<<m)]
                            assert all(gain[a]+gy[b]>=n for a,b in states)
                        maximum = max(maximum,sum(y))
                    best = min(best,sum(x)+maximum)
                assert best == wanted['reserve']
    print('instances, initial vectors, state-report combinations before crossing vectors',
          instances,lists,worlds)


def envelope():
    # Direct sweep of all integer equal levels and all possible visible counts.
    checked = 0
    for m in range(1,20):
        for h in range(m+1):
            for n in range(1,42):
                best = min(m*q+max(s*max(0,n-s*q)+h*max(0,n-(s+1)*q)
                              for s in range(m-h+1)) for q in range(1,n+1))
                assert best == plan(m,n,h)['reserve']
                checked += 1
    for k,h,u in product(range(1,30),range(12),[1,17,10**16]):
        m = k*(k+h)+h
        n = (2*k+h)*u
        assert plan(m,n,h)['reserve']==(k+h)*n
    print('equal-level sweeps, exact families',checked,29*12*3)
    for x in [(0,1,0),(1,0,0),(3,1,-1),(2,4,3)]:
        try:
            plan(*x)
        except ValueError:
            continue
        raise AssertionError(x)
    for x in ['---','??','??!']:
        try:
            respond([1]*3,5,x)
        except ValueError:
            continue
        raise AssertionError(x)


def labels():
    assert len(set(code()))==len(code())==246
    for row in code():
        assert len(row)==9 and min(row)>=0 and sum(row)<=9
    used = set()
    for a in range(1,512):
        token = encode(a)
        used.add(token)
        y = code()[token]
        assert a.bit_count()+min(v for i,v in enumerate(y) if a>>i&1)>=6
    requirements = [tuple((6-a.bit_count())*((a>>i)&1) for i in range(9))
                    for a in range(1,512) if 2<=a.bit_count()<=4]
    assert len(used)==len(requirements)==246
    for a,b in combinations(requirements,2):
        assert sum(map(max,a,b))>9
    print('masks, labels, incompatible pairs',511,len(used),comb(len(used),2))


def totals():
    x = [17,18,20,24]
    prices = []
    for mask in range(1,16):
        total = sum(v for i,v in enumerate(x) if mask>>i&1)
        assert total%16==mask
        prices.append(sum(x)+mask.bit_count()*max(0,64-total))
    assert max(prices)==137


def evidence():
    rows = []
    for trial,(tag,h,n,x,truth,j,r,label) in enumerate(campaign()):
        y = recourse(x,n,r,label)
        first = sum(v for i,v in enumerate(x) if truth[i])
        final = y[j]
        positions = sum(x)+sum(y)
        workers = len(x)+sum(v>0 for v in y)
        exits = workers-sum(truth)-int(final>0)
        done = first+final
        assert done>=n and positions==plan(len(x),n,h)['reserve']
        rows.append([trial,tag,h,n,r,label,j,sum(x),sum(y),first,final,positions,workers,
                     workers,exits,done,done*56])
    with (BASE/'data'/'observations.csv').open(newline='') as f:
        actual = list(csv.reader(f))
    assert actual == [FIELDS]+[list(map(str,row)) for row in rows]
    totals = [sum(row[j] for row in rows) for j in range(11,17)]
    assert totals==[276002,820,820,706,30751,1722056]
    print('trials, volume, workers, busy, exits, opens, bytes',len(rows),*totals)


def frontier():
    stream = StringIO()
    w = csv.writer(stream,lineterminator='\n')
    w.writerow(['lanes','target','late','grant','budget','fixed','worst_report'])
    for m in (4,9,16,25,64):
        for n in (6,1024,10001):
            last = 0
            for h in range(m+1):
                d = plan(m,n,h)
                assert last <= d['reserve'] <= m*n
                last = d['reserve']
                w.writerow([m,n,h,d['grant'],last,m*n,d['worst_report']])
    return stream.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    direct()
    envelope()
    labels()
    totals()
    evidence()
    assert (BASE/'frontier.csv').read_text() == frontier()
    print('All Paper 25 checks passed.')
