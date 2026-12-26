"""Independent proof checker using monotone box exclusions instead of roots."""
# SPDX-License-Identifier: MIT
import csv
import hashlib
import io
import json
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path
from zipfile import ZipFile

def load(filename):
    assert hashlib.sha256(Path(filename).read_bytes()).hexdigest()==(
        '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba')
    result={}
    with ZipFile(filename) as source:
        for name,part,count in [('sweep','fidelity',10500),('tomography','tomography',4500)]:
            file,=[path for path in source.namelist() if part in path and
                   path.endswith('_client_link_layer_request_timestamps.csv')]
            rows=csv.DictReader(io.StringIO(source.read(file).decode('ascii')))
            times=[int(row['egp_create']) for row in rows]
            assert len(times)==count and all(x<y for x,y in zip(times,times[1:]))
            result[name]=[x-times[0] for x in times]
    return result

def compact(cuts,total):
    """Find a single or 4:1 pair of path cuts proving a strict lower bound."""
    scale=10**6
    def proves(cut):
        # Each integer square root gives a lower bound on a scaled radical.
        *abc,s=cut
        return sum(isqrt(z*scale**2) for z in abc)**2 > total*s*scale**2
    for i,cut in enumerate(cuts):
        if proves(cut): return [(i,1)]
    for i,c in enumerate(cuts):
        for j,d in enumerate(cuts):
            if i!=j and proves(tuple(4*x+y for x,y in zip(c,d))):
                return [(i,4),(j,1)]
    raise AssertionError('no compact certificate at tested precision and weights')

def audit(row,times):
    U,D,F=row['rates']
    K=row['budget']
    full={'direct':10156,'chain':15642}[row['trust']]
    assert min(U,D,F)>0 and U+D+F==row['total'] and row['deadline_us']==50000
    after=-1
    offers=[]
    # Independently compute feasibility by tracking each possible allowance.
    first=worst=0
    server=[0]*(K+1)
    finished=[0]*(K+1)
    for now in times:
        offered=row['policy']=='offer' and now<=after
        if not offered: after=now+1000000
        offers.append(offered)
        start=now*U*D*F
        first=max(first,start)+(1658 if offered else 1387)*8000*D*F
        prev=server
        server=[]
        for b in range(K+1):
            end=max(prev[b],first)+(1329 if offered else full)*8000*U*F
            if offered and b:
                end=max(end,max(prev[b-1],first)+full*8000*U*F)
            server.append(end)
            finished[b]=max(finished[b],end)+640000*U*D
        worst=max(worst,finished[K]-start)
    assert Fraction(worst,U*D*F)==Fraction(row['worst_us'])<=50000
    # Derive path coefficients directly from offer counts in both intervals.
    cuts=[]
    for i,p,q,j in row['cuts']:
        assert 0<=i<=p<=q<=j<len(times)
        A=1387*(p-i+1)+271*sum(offers[i:p+1])
        B=full*(q-p+1)-(full-1329)*max(0,sum(offers[p:q+1])-K)
        C=80*(j-q+1)
        S=50000+times[j]-times[i]
        cuts.append((8000*A,8000*B,8000*C,S))
    # For each rectangle use the most generous value of each separate rate.
    # If even those simultaneous maxima fail one cut, no point works.
    total=U+D+F-1
    witness=compact(cuts,total)
    print(row['clock'],row['trust'],row['policy'],row['budget'],
          'total',total+1,'(path,weight)',[(row['cuts'][i],w) for i,w in witness])
    boxes=[(1,total-2,1,total-2)]
    checked=0
    while boxes:
        x,X,y,Y=boxes.pop()
        checked+=1
        M=total-x-y
        if M<1: continue
        X,Y=min(X,total-y-1),min(Y,total-x-1)
        if any(a*Y*M+b*X*M+c*X*Y>s*X*Y*M for a,b,c,s in cuts):
            continue
        assert X>x or Y>y,('counterexample',x,y,M)
        if X-x>Y-y:
            m=(X+x)//2
            boxes.extend([(x,m,y,Y),(m+1,X,y,Y)])
        else:
            m=(Y+y)//2
            boxes.extend([(x,X,y,m),(x,X,m+1,Y)])
    return checked,len(witness)

def run():
    clocks=load(sys.argv[1])
    rows=json.loads(Path(sys.argv[2]).read_text())
    assert len(rows)==16
    assert {(r['clock'],r['trust'],r['policy'],r['budget']) for r in rows}=={
            (c,t,p,b) for c in clocks for t in ('direct','chain')
            for p,b in [('offer',0),('offer',1),('offer',2),('full',0)]}
    checks,sizes=zip(*(audit(row,clocks[row['clock']]) for row in rows))
    assert sorted(sizes)==[1]*15+[2]
    print('Verified exact worst delays and all 16 minimum totals,',
          sum(checks),'rectangles checked, 15 singleton certificates, one pair.')

if __name__=='__main__': run()
