# SPDX-License-Identifier: MIT
"""Historical issuance-shape replay with public 2026 scale and weight anchors."""
import csv,json
from datetime import date,timedelta
from pathlib import Path
from itertools import product
from fractions import Fraction
from math import ceil,comb
from statistics import median
from refresh import Receipt,counts,viability,blackout,worst_certificate,check_interval,replay
HERE=Path(__file__).resolve().parent


def data():
    rows={}
    for v in csv.DictReader(open(HERE/'data/issuance.tsv'),delimiter='\t'):
        t=date.fromisoformat(v['date']);c=int(v['certs_issued'])
        if t in rows:assert rows[t]==c
        rows[t]=c
    ds=sorted(rows)[-112:];assert all(b-a==timedelta(days=1) for a,b in zip(ds,ds[1:]))
    shares=[int(r['weight']) for r in csv.DictReader(open(HERE/'data/issuer-shares.csv'))]
    return [(ds[i], [rows[t] for t in ds[i:i+56]]) for i in (0,56)],shares


def release_shape(values,shares,scale,quantum):
    """Daily rates shape a synthetic hourly total; divide amongst CA weights,
    then assume at most one landmark per managed log each hour, each log
    allocated a <=quantum hypothetical issued-entry batch. Logs are modeled.
    """
    mean=Fraction(sum(values),len(values));z=sum(shares)
    return [sum(ceil(Fraction(scale*v*share,1)/(mean*z*quantum)) for share in shares) for v in values for _ in range(24)]


def histogram(jobs_per_tick,lag,life):
    T=len(jobs_per_tick)+lag
    R=[];D=[];E=[];acc=[0]
    for z in jobs_per_tick:acc.append(acc[-1]+z)
    total=acc[-1]
    def pref(t):return acc[max(0,min(t+1,len(jobs_per_tick))) ]
    for t in range(T):R.append(pref(t));D.append(pref(t-lag));E.append(pref(t-life-1))
    assert R[-1]==D[-1]==total
    return R,D,E


def caps(released,T,kind):
    if kind=='peak':return [max(released)]*T
    b=ceil(Fraction(sum(released)*11,len(released)*10))
    if kind=='lean':return [b]*T
    # Time-of-day planned service capacity, not a measured link trace.
    return [max(1,b//2) if 0<=t%24<4 else ceil(Fraction(b*12,10)) for t in range(T)]


def eager_peak(R,D,E,B):
    x=0;peak=0
    for r,d,e,b in zip(R,D,E,B):
        x=min(r,x+b);assert x>=d;peak=max(peak,x-e)
    return peak


def main():
    blocks,shares=data();rows=[];infeas=0;checked=0;headline=None
    for (start,shape),scale,quantum,life,lag,c_kind,f in product(blocks,(591000,5400000),(50000,200000),(168,1128),(2,8,24,48),('peak','lean','diurnal'),(0,2,7)):
        released=release_shape(shape,shares,scale,quantum);R,D,E=histogram(released,lag,life);B=caps(released,len(R),c_kind)
        m,w=worst_certificate(R,D,E,B,f)
        if m is None:
            infeas+=1;assert check_interval(R,D,E,B,f,None,w);e=None
        else:
            assert m==0 or check_interval(R,D,E,B,f,m-1,w)
            e=eager_peak(R,D,E,B);assert e>=m
        row=dict(start=str(start),scale_h=scale,entries_per_modeled_log_h=quantum,expiry_h=life,lag_h=lag,cap_profile=c_kind,outage_budget=f,
                 records=R[-1],ticks=len(R),nominal_min_service=min(B),nominal_max_service=max(B),peak_release=max(released),
                 exact_peak=m,eager_peak=e,saved_fraction=None if m is None else 1-m/e)
        rows.append(row)
        if (str(start),scale,quantum,life,lag,c_kind,f)==(str(blocks[0][0]),591000,50000,168,48,'lean',7) and m is not None:
            jobs=[Receipt(t,t+lag,t+life) for t,n in enumerate(released) for _ in range(n)]
            assert counts(jobs,len(R))==(R,D,E)
            v=viability(R,D,E,[m]*len(R),blackout(B,f));assert v[0][f][0]==0
            # Explicit identity-level receipt/control audit at full replay size.
            plan,sizes=replay(jobs,B,[m]*len(R),f,[],v);assert max(sizes)==m
            plan2,sizes2=replay(jobs,B,[m]*len(R),f,w[2],v);assert max(sizes2)<=m
            headline=dict(row=row,release_histogram=released,capacities=B,memory=m,
                          witness=dict(a=w[0],b=w[1],lost_ticks=w[2]),
                          no_outage_residents=sizes,witness_outage_residents=sizes2)
            checked+=1
    with open(HERE/'results.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    good=[r for r in rows if r['exact_peak'] is not None]
    print('public source periods',[(str(t),min(v),max(v),sum(v)) for t,v in blocks], 'weights sum',sum(shares))
    print('modeled configurations',len(rows),'feasible',len(good),'infeasible with interval certificate',infeas)
    print('strict memory reductions',sum(r['saved_fraction']>0 for r in good),'median saved',round(median(r['saved_fraction'] for r in good),6),'max',round(max(r['saved_fraction'] for r in good),6))
    for b in (168,1128):
        for f in (0,2,7):
            g=[r for r in good if r['expiry_h']==b and r['outage_budget']==f]
            print('expiry',b,'outages',f,'feasible',len(g),'median saved',round(median(r['saved_fraction'] for r in g),6))
    for lag in (2,8,24,48):
        for f in (0,2,7):
            g=[r for r in good if r['expiry_h']==168 and r['lag_h']==lag and r['outage_budget']==f]
            print('short-lived lag',lag,'outages',f,'feasible',len(g),'median saved',round(median(r['saved_fraction'] for r in g),6) if g else None)
    assert headline is not None
    (HERE/'witness.json').write_text(json.dumps(headline,indent=2)+'\n')
    t=headline['row']['ticks'];f=headline['row']['outage_budget'];w=headline['witness']
    print('headline',headline['row']);print('witness',w,'certificate lower bound confirmed, full identity replays',checked*2)
    print('scenario count',sum(comb(t,k) for k in range(f+1)),'scalar states', (t+1)*(f+1))

if __name__=='__main__':main()
