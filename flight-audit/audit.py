# SPDX-License-Identifier: MIT
"""Verify every measurement and compute the registry-weighted scenarios."""
import csv, itertools
from fractions import Fraction as F
from pathlib import Path
from verify import optimum

root=Path(__file__).resolve().parent
def size(profile,n,mask):
    return 220+n+12*(profile=='mixed')+sum(x for i,x in enumerate((1220,1253,1669)) if mask & (1<<i))

def packets(x,t):
    # Restricted to the two varint widths and CRYPTO offsets of this study.
    assert 1400<=x<4500 and 0<=t<=256
    capacity=1157-t-int(t>=64)
    return 1+(x-2)//capacity

def audit():
    seen=set()
    with (root/'measured.csv').open() as f:
        it=csv.reader(f)
        assert next(it)=='profile length mask server ch1 before retry after hrr ch2 second total'.split()
        for profile,*row in it:
            n,m,j,x,u,r,v,h,y,z,d=map(int,row)
            key=(profile,n,m,j)
            assert key not in seen
            seen.add(key)
            k=m.bit_count()
            assert x==size(profile,n,m)
            assert u==r==packets(x,0)==k+1
            assert v==packets(x,60)==k+1+int(k==3 and x>4389)
            assert h==int(not m & (1<<j))
            assert y==h*size(profile,n,1<<j) and z==2*h
            assert d==u+v+z
    assert seen==set(itertools.product(['only','mixed'],range(6,44),range(1,8),range(3)))
    print('Verified',len(seen),'handshake rows')
    assert packets(4389,60)==4 and packets(4390,60)==5
    assert packets(2195,60)==2 and packets(2196,60)==3
    with (root/'lengths.csv').open() as f:
        counts={int(r['length']):int(r['count']) for r in csv.DictReader(f)}
    N=sum(counts.values())
    assert N==17301 and min(counts)==6 and max(counts)==43
    for profile in ('only','mixed'):
        print(profile)
        for t in [60,61,63,64,73,256]:
            more=sum(c for n,c in counts.items() if packets(size(profile,n,7),t)>4)
            print('token',t,'names >4',more,'percent',round(100*more/N,4))
            if t!=60:
                continue
            q=F(more,N)
            for a,b in [(F(1,3),F(1,6)),(F(1,5),F(1,6)),(F(1,3),F(1,20)),(F(1,6),F(1,6)),(F(1,3),q/3)]:
                v=8-4*b+max(0,q-3*b,q*(1-3*a))
                s=8-4*b+q*max(0,1-3*b)
                assert v==optimum(q,a,b,False) and s==optimum(q,a,b,True)
                lo=min(a,b/q)
                hi=(b-q*lo)/(1-q)
                # HRR rates in long and short classes for a saturating solution.
                assert 0<=hi<=lo<=a and (1-q)*hi+q*lo==b
                print('a,b',a,b,'shared,conditional,bytes saved,% saved,long HRR,short HRR',
                      *[round(float(x),6) for x in (s,v,1200*(s-v),100*(s-v)/s,lo,hi)])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    audit()
