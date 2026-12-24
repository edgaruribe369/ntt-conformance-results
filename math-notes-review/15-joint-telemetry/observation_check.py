"""Offline audit for the local encrypted retrieval study. Standard library only.

python3 -B observation_check.py
python3 -B observation_check.py my-fresh.csv

The script checks the collected timing fields and re-evaluates the recorded
statistics. The authentication operations themselves are in measure.py.
"""
import argparse
from bisect import bisect_right
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import permutations, combinations_with_replacement
from pathlib import Path
import random
from statistics import median

SOURCE = Path(__file__).resolve().with_name('observations.csv')
FIELDS = 'pass order image bytes parts lookup_ns unwrap_ns read_ns open_ns total_ns verified'.split()
KEYS = ((),('bytes',),('parts',),('bytes','parts'),('image',))

def read_rows(path):
    with path.open(encoding='utf-8',newline='') as f:
        it = csv.DictReader(f)
        assert it.fieldnames == FIELDS
        rows = [{k:int(v) for k,v in r.items()} for r in it]
    assert len(rows)==24*96
    rng=random.Random(20261223)
    for p in range(-2,24):
        idx=list(range(96))
        rng.shuffle(idx)
        if p<0:
            continue
        for j,i in enumerate(idx):
            r=rows[p*96+j]
            assert (r['pass'],r['order'],r['image'])==(p,j,i)
            assert r['bytes']==(65536,1048576)[i//48]
            assert r['parts']==(1,16)[i//24%2]
            assert min(r[k] for k in FIELDS[5:9])>0 and r['verified']==1
            r['x']=r['lookup_ns']+r['unwrap_ns']
            r['y']=r['read_ns']+r['open_ns']
            assert r['x']+r['y']==r['total_ns']
    return rows[:384],rows[384:]

def quantile(values,percent):
    z=sorted(values)
    return z[(len(z)*percent-1)//100]

def grouped(samples,fields):
    pairs=defaultdict(list)
    for r in samples:
        pairs[tuple(r[k] for k in fields)].append((r['x'],r['y']))
    return [(sorted(x),sorted(y)) for x,y in map(lambda q:zip(*q),pairs.values())]

def bounds(x,y,d):
    """Sorted margins. Match largest x to smallest y for maximum on-time count.
    For maximum late, match smallest x to largest y. Unmatched rows are paired
    arbitrarily after the favorable edges have been exhausted.
    """
    n=len(x)
    good=0
    for a in reversed(x):
        if a+y[good]<=d:
            good+=1
    late=0
    for a in x:
        if a+y[n-1-late]>d:
            late+=1
    return n-good,late

def dual(x,y,d):
    """Independent lower/upper bounds from prefix Hall deficiencies."""
    n=len(x)
    lo=max([0]+[n-i-bisect_right(y,d-a) for i,a in enumerate(x)])
    hi=min([n]+[(n-1-i)+n-bisect_right(y,d-a) for i,a in enumerate(x)])
    return lo,hi

def estimate(group,d):
    lo=hi=0
    mean=Fraction(0)
    for x,y in group:
        l,h=bounds(x,y,d)
        assert (l,h)==dual(x,y,d)
        lo+=l
        hi+=h
        mean+=Fraction(sum(len(y)-bisect_right(y,d-v) for v in x),len(x))
    return lo,mean,hi

def deadline(group,late_allowed):
    """Smallest integer deadline certifying at most late_allowed misses."""
    low=-1
    high=max(x[-1]+y[-1] for x,y in group)
    while high>low+1:
        mid=(high+low)//2
        if sum(bounds(x,y,mid)[1] for x,y in group)>late_allowed:
            low=mid
        else:
            high=mid
    assert estimate(group,high)[2]<=late_allowed < estimate(group,high-1)[2]
    return high

def brute():
    count=0
    for n in range(1,5):
        seq=list(combinations_with_replacement(range(3),n))
        for x in seq:
            for y in seq:
                for d in range(-1,5):
                    a=[sum(u+v>d for u,v in zip(x,b)) for b in permutations(y)]
                    assert estimate([(x,y)],d)==(min(a),Fraction(sum(a),len(a)),max(a))
                    count+=1
    print(count,'finite permutation checks')

def report(path):
    pilot,test=read_rows(path)
    n=len(test)
    groups=[grouped(test,key) for key in KEYS]
    print('Retained measurements',len(test)+len(pilot),'calibration',len(pilot),'evaluation',n)
    print('Reporting contracts in order',KEYS)
    print('Percentile, pilot threshold (ns), aligned late, (low, random mean, high) by contract')
    values=[]
    for p in (50,75,90,95,99):
        d=quantile([r['total_ns'] for r in pilot],p)
        observed=sum(r['total_ns']>d for r in test)
        intervals=[estimate(g,d) for g in groups]
        pretty=[(l,round(float(avg),3),h) for l,avg,h in intervals]
        print(p,d,observed,pretty)
        for l,m,h in intervals:
            assert l<=observed<=h and l<=m<=h
        for i,j in [(0,1),(0,2),(1,3),(2,3),(3,4)]:
            assert intervals[i][0]<=intervals[j][0] and intervals[j][2]<=intervals[i][2]
        values.append([p,d,observed,[(l,h) for l,m,h in intervals]])
    print('Percentile, aligned empirical deadline (ns), certifiable deadline by contract (ns)')
    deadlines=[]
    for p in (50,75,90,95,99):
        k=n*(100-p)//100
        aligned=quantile([r['total_ns'] for r in test],p)
        costs=[deadline(g,k) for g in groups]
        assert min(costs)>=aligned
        print(p,aligned,costs)
        deadlines.append([p,aligned,costs])
    print('Evaluation medians by size and parts in ns for X, Y, total')
    medians=[]
    for i in (65536,1048576):
        for j in (1,16):
            z=[r for r in test if r['bytes']==i and r['parts']==j]
            components=[median(r[k] for r in z) for k in ['x','y','total_ns']]
            assert len(z)==480
            medians.append(components)
            print(i,j,len(z),components)
    print('Diagnostic binary partitions of the four classes, mask and five certifiable deadlines')
    split=[]
    for mask in range(1,8):
        for r in test:
            r['group']=(mask>>(r['image']//24))&1
        g=grouped(test,['group'])
        row=[deadline(g,n*(100-p)//100) for p in (50,75,90,95,99)]
        print(mask,row)
        split.append(row)
    if path.resolve()==SOURCE:
        assert medians==[[4458,34708,39292],[34042,51667,85833.5],
                         [4458,308000,313541.5],[33958.5,428854,463708.5]]
        assert values==[
            [50,174708,967,[(961,979),(961,977),(963,975),(963,974),(963,970)]],
            [75,410541,432,[(348,547),(348,519),(420,520),(420,487),(421,467)]],
            [90,496792,160,[(117,223),(117,203),(155,222),(155,200),(155,186)]],
            [95,570500,65,[(37,101),(37,91),(60,100),(60,91),(61,77)]],
            [99,668625,14,[(5,26),(5,23),(11,26),(11,23),(11,17)]]]
        assert deadlines==[
            [50,226208,[287042,277917,249459,244125,231916]],
            [75,392541,[426918,420792,423834,413875,405459]],
            [90,482625,[510708,501250,510708,500751,492959]],
            [95,539208,[574749,563416,572167,562584,552666]],
            [99,650208,[692125,680000,692125,680000,652958]]]
        assert [i+1 for i,a in enumerate(split) if a[3]==min(b[3] for b in split)]==[2,3]
        assert min(a[3] for a in split)==563416
        assert min(a[1] for a in split)==420792
        assert [i+1 for i,a in enumerate(split) if a[0]==min(b[0] for b in split)]==[4]
        assert min(a[0] for a in split)==244667
        assert round(float(estimate(groups[0],570500)[1]),3)==51.367
        print('Published measurement tables checked')
    return values,deadlines

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',nargs='?',type=Path,default=SOURCE)
    args=p.parse_args()
    brute()
    v,d=report(args.input)
