"""Check arithmetic, archived measurements, regime boundaries and small mixed groups."""
# SPDX-License-Identifier: MIT
from collections import Counter
from fractions import Fraction as F
from csv import reader
from random import Random
from plan import *
from validation.counts import optimal
from validation.exhaustive import exhaustive

if not __debug__:
    raise SystemExit("Enable assertions")
sharp=F(216184,1346023)
a=F(76,61)
assert [[61*cost(3,m,d,1424,a) for m in (1,2,3)] for d in [OLD,NEW]]==[
    [764050,764050,822000],[1346023,1163267,1129839]]
assert 1-F(1129839,1346023)==sharp
assert 1524*1525<1900*NEW<1525*1526
assert F(22,51)**2<F(19,102)
assert F(29,73)**2+F(3,NEW)<sharp

payloads=[1,127,128,255,256,1024,1424,1799,1800,4096,5837,16384,19137,55296,65535,65536,LIMIT]
shapes=[t for n in range(1,40) for t in [(n,0,0),(0,n,0),(0,0,n)]]
shapes.extend([(0,1,5),(0,5,1),(0,3,3),(0,6,6),(0,19,20)])
expected={(p,*shape) for p in payloads for shape in shapes}
total=0
with open('measurements.csv') as f:
    lines=reader(f)
    next(lines)
    for row in lines:
        p,i,j,k,x,size,success=map(int,row)
        expected.remove((p,i,j,k))
        assert x==i*OLD+j*NEW+k*HIGH
        assert size==length(p,x) and success==(1 if i else j+k)
        total+=success
assert not expected
print(len(payloads)*len(shapes),'wire sizes;',total,'plaintext recoveries')

tests=0
grid={1,LIMIT,1424,60000}
for d in (OLD,NEW):
    for s in range(1,40):
        for b in breaks(s*d):
            grid.update((b-1,b))
for p in sorted(grid):
    for price in [F(1,101),F(76,61),F(33,7),F(16)]:
        plans=[]
        for d in [OLD,NEW]:
            f=[length(p,i*d) for i in range(40)]
            charges=[(i+price)*f[i] for i in range(40)]
            dp=[(0,0)]
            for n in range(1,40):
                best=min((dp[n-i][0]+charges[i],dp[n-i][1]+1) for i in range(1,n+1))
                assert best[0]==cost(n,best[1],d,p,price)
                dp.append(best)
            plans.append(dp)
        for n in range(1,40):
            m=plans[0][n][1]
            val,k=plans[1][n]
            assert k>=m
            stale=cost(n,m,NEW,p,price)
            assert 0<=1-val/stale<=sharp
            tests+=1
print(tests,'rational-price comparisons with unrestricted DP')
rng=Random(9936)
for _ in range(250):
    n=rng.randint(1,8)
    widths=rng.choices([NEW,HIGH],k=n)
    p=rng.randint(52000,65536)
    a=rng.randint(1,16)
    f=lambda x:length(p,x)
    lo,hi,plan=bounds(widths,p,a)
    val,witness=optimal(widths,f,a)
    assert lo<=val<=hi and val==exhaustive(widths,f,a)[0]
    assert sum(plan)==n
    assert Counter(x for g in witness for x in g)==Counter(widths)
d=[NEW,HIGH]*6
lo,hi,_=bounds(d,55296,1)
assert lo<=898534<hi==898555
assert optimal(d,lambda x:length(55296,x))[0]==898534
print('250 mixed checks and mixed boundary passed')
from compare import compare
demo=compare(3,1424,'76/61')
assert 1-demo['retuned'][-1]/demo['inherited'][-1]==sharp
for args in ((0,1,1),(40,1,1),(3,0,1),(1,LIMIT+1,1),(2,9,0),(2,1,17)):
    try:
        compare(*args)
    except ValueError:
        continue
    raise AssertionError(args)
for p in grid:
    for n in (1,2,3,10,19,39):
        r=compare(n,p,1)
        assert 0<=1-r['retuned'][-1]/r['approximate'][-1]<=F(5,1322)
print('Calculator domain and approximation checks passed')
