# SPDX-License-Identifier: MIT
"""Independent O(n(K+1)) DP over remaining decline allowances, integer arithmetic."""
from collections import Counter, deque
from csv import DictReader
import io, json, sys, zipfile, hashlib
from pathlib import Path
from fractions import Fraction as F

z=zipfile.ZipFile(sys.argv[1])
def clock(k):
    name,=[n for n in z.namelist() if n.endswith('_client_link_layer_request_timestamps.csv') and ('tomography' if k=='tomography' else 'fidelity') in n]
    raw=z.read(name)
    x=[int(i['egp_create']) for i in DictReader(io.StringIO(raw.decode('ascii')))]
    assert all(a<b for a,b in zip(x,x[1:]))
    print(k,len(x),hashlib.sha256(raw).hexdigest(),x[-1]-x[0])
    return [r-x[0] for r in x]
def values(R,trust,offers=True):
    last=None
    V=[]
    for r in R:
        o=offers and last is not None and r<=last+1_000_000
        if not o: last=r
        V.append((r,1658 if o else 1387,1329 if o else 10156 if trust=="direct" else 15642,o))
    return V
def dynamic(V,K,U,D,FN,delta):
    A=B=0
    scale=max(U,1)*D*max(FN,1)
    x=8000*scale//U if U else 0
    y=8000*scale//D
    z=8000*scale//FN if FN else 0
    finish=0
    b=[0]*(K+1)
    worst=0
    for r,a,s,o in V:
        A=max(A,scale*r)+x*a
        for k in range(K,-1,-1):
            b[k]=max(A,b[k])+y*s
            if k and o: b[k]=max(b[k],max(A,b[k-1])+y*(s+delta))
        finish=max(finish,b[K])+80*z
        worst=max(worst,finish-r*scale)
    return F(worst,scale)
def shared(V,U,D,delta,W):
    first=deque(enumerate(V))
    endings=deque()
    now=server=worst=0
    while first or endings:
        if endings and endings[0][0]<=now:
            _,r=endings.popleft()
            now+=640000*D
            worst=max(worst,now-r*U*D)
        elif first and first[0][1][0]*U*D<=now:
            i,(r,a,s,o)=first.popleft()
            now+=a*8000*D
            server=max(server,now)+(s+delta*(i in W))*8000*U
            endings.append((server,r))
        else:
            now=min(first[0][1][0]*U*D if first else float("inf"),endings[0][0] if endings else float("inf"))
    return F(worst,U*D)
def check_lower(V,K,T,D,delta):
    lo,hi=1,T-1
    while lo<hi:
        m=(lo+hi)//2
        f1=dynamic(V,K,m,D,T-m,delta)
        f2=dynamic(V,K,m+1,D,T-m-1,delta)
        if f1<=f2: hi=m
        else: lo=m+1
    assert dynamic(V,K,lo,D,T-lo,delta)>50_000
def check_path(V,w,K,U,D,f,delta):
    i,p,q,j=[w[a] for a in ['start','first_pivot','second_pivot','end']]
    assert 0<=i<=p<=q<=j<len(V)
    W=set(w["declines"])
    assert len(W)==len(w["declines"])<=K and all(p<=h<=q and V[h][3] for h in W)
    return (V[i][0]-V[j][0]+F(sum(v[1] for v in V[i:p+1])*8000,U)+
        F((sum(v[2] for v in V[p:q+1])+len(W)*delta)*8000,D)+F((j-q+1)*640000,f))
data=json.loads(Path('headroom-results.json').read_text())
seeds=json.loads(Path('headroom-inputs.json').read_text())
counts=Counter()
for clk in ['sweep','tomography']:
    R=clock(clk)
    for trust in ['direct','chain']:
        delta=(10156 if trust=='direct' else 15642)-1329
        label=f'{clk}-{trust}'
        cases=json.loads(Path(label+'.json').read_text())
        assert cases['offered']==sum(v[3] for v in values(R,trust)) and cases['requests']==len(R)
        for row in cases['cases']:
            V=values(R,trust,row['policy']=='offer')
            K,D=row['budget'],row['downlink']
            if 'total_up' not in row:
                counts['infeasible']+=1
                assert dynamic(V,K,0,D,0,delta)>=50000
                continue
            counts['feasible']+=1
            U,FN,W=row['first'],row['finish'],row['witness']
            assert U+FN==row['total_up']
            assert dynamic(V,K,U,D,FN,delta)==F(W['lag'],W['scale'])==check_path(V,W,K,U,D,FN,delta)<=50000
            assert shared(V,U+FN,D,delta,W['declines'])==F(row['shared_on_reserved_witness_us'])
            check_lower(V,K,U+FN-1,D,delta)
        for row,seed in zip(next(g['cases'] for g in data if g['clock']==clk and g['trust']==trust),seeds[label],strict=True):
            K=row['budget']
            assert K==seed['budget'] and row['prior_two_stage_rate_kbps']==seed['total_kbps']==seed['uplink_kbps']+seed['downlink_kbps']
            V=values(R,trust,not seed['all_full'])
            assert dynamic(V,K,1500,seed["downlink_kbps"]-1,0,delta)>=50000
            for s in row['sizing']:
                counts['headroom']+=1
                U,D,FN=s['first_kbps'],s['down_kbps'],s['finished_kbps']
                assert U+D+FN==s['total_kbps']
                ratio=s['first_two_headroom_pct']+100
                assert U==(seed['uplink_kbps']*ratio+99)//100 and D==(seed['downlink_kbps']*ratio+99)//100
                assert dynamic(V,K,U,D,0,delta)==F(s['prior_max_lag_exact_us'])
                assert dynamic(V,K,U,D,FN,delta)<=50000<dynamic(V,K,U,D,FN-1,delta)
        print(label,'verified',counts,flush=True)
