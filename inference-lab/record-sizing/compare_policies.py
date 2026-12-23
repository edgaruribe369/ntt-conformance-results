# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact reweighting of the TLS observations and an out-of-catalog audit."""
from interval import main as certify, F, blocks, LO, HI, GUARD
from objects import HERE, PIN, check
from math import lcm
import json, random

def read(file):
    return json.loads((HERE/file).read_text())

def interval_policy():
    coeff={100:49,101:7,130:19,**{j:4 for j in range(131,138)}}
    z=sum(F(a,u+22) for u,a in coeff.items())
    return {u:F(a,u+22)/z for u,a in coeff.items()}

def choose_once(p,rng=None):
    """Select one integer for an entire session independent of order and content."""
    check(sum(p.values())==1 and min(p.values())>0,'weights')
    q=lcm(*(w.denominator for w in p.values()))
    ticket=(rng or random.SystemRandom()).randrange(q)
    for u,w in p.items():
        ticket-=int(q*w)
        if ticket<0:
            return u
    raise ArithmeticError('sampling')

def audit(p,frames):
    d=lcm(*(v.denominator for v in p.values()))
    coeff=[(u,int(w*d)) for u,w in p.items()]
    failure=weight=paircount=0
    worst=expected=F(0)
    units=set()
    total=0
    for x in frames:
        bad=numerator=0
        for u,w in coeff:
            bill=(u+22)*blocks(x,u)
            if 5*bill>7*(x+22):
                units.add(u)
                bad+=w
                paircount+=1
            if bill*worst.denominator>worst.numerator*(x+22):
                worst=F(bill,x+22)
                first=x,u
            numerator+=w*bill
        if bad:
            failure+=1
        if bad>weight:
            weight=bad
            witness=x
        if numerator*expected.denominator>expected.numerator*d*(x+22):
            expected=F(numerator,d*(x+22))
            peak=x
        total+=numerator
    return dict(peak_expected_ratio=str(expected),first_peak=peak,
                expected_overhead_pct=round(100*float(expected-1),9),
                peak_realized_ratio=str(worst),first_peak_pair=first,
                largest_overhead_pct=round(100*float(worst-1),9),
                positions_over_cap=failure,unit_position_pairs_over_cap=paircount,
                distinct_units_over_cap=len(units),max_violation_probability=round(weight/d,9),
                first_max_violation_size=witness if weight else None,
                uniform_mean_bytes=round(total/d/len(frames),6))

def main():
    proof=certify()
    old={int(u):F(v) for u,v in read('../record-order/policies.json')['certifi_source_cap']['units'].items()}
    new=interval_policy()
    rng=random.Random(20261223)
    check(all(choose_once(new,rng) in new for _ in range(1000)),'support')
    x={'certifi':[n+4 for n in read('../record-order/corpus-results.json')['lengths']['certifi']],
       'sigstore-python':[row['length']+4 for row in PIN]}
    policies={'catalog':old,'interval':new,'fixed107':{107:F(1)}}
    results={k:{q:audit(p,a) for q,a in dict(x,domain=range(LO,HI+1)).items()} for k,p in policies.items()}
    check(results['interval']['domain']['peak_expected_ratio']==proof['optimum']['value'],'primal')
    check(results['interval']['domain']['peak_realized_ratio']==proof['optimum']['guard'],'guard')
    check(results['catalog']['domain']['positions_over_cap']==52,'mismatch count')
    g1,g2=[read('go/go'+ver+'.interval.json') for ver in ['1.26.12','1.27.5']]
    check([g1.pop('GoVersion'),g2.pop('GoVersion')]==['go1.26.12','go1.27.5'] and g1==g2,'Go releases')
    ssl=read('openssl.json')
    compared=0
    for c in g1['Catalogs']:
        name=c['Name']
        measures={u:(n,b,h) for u,n,b,h in ssl['one_trace_per_condition'][name]}
        check(len(measures)==74 and set(proof['candidate_units'])<=measures.keys(),'coverage')
        for row in c['Conditions']:
            u=row['Unit']
            m=c['Passes']*sum(blocks(a,u) for a in x[name])
            n,b,h=measures[u]
            check(n==m==row['Writes'] and b==m*(u+22),'cost')
            if row['DynamicRecordSizingDisabled'] or u<=1186:
                check(b==row['WireBytes'] and h==row['TraceSHA256'],'same partition')
            else:
                check(0<row['WireBytes']-b==22*row['ExtraRecords']<=198,'startup')
            compared+=1
        for k,p in policies.items():
            check(max(p)<=1186 and p.keys()<=measures.keys(),'support measured')
            mean=sum(w*measures[u][1] for u,w in p.items())/(c['Passes']*len(x[name]))
            check(round(float(mean),6)==results[k][name]['uniform_mean_bytes'],'paired average')
    s=ssl['totals']
    totals={k:2*g1[k]+s[j] for k,j in zip(['Connections','FramesChecked','Records','WireBytes','PermutationsCompared'],
                                         ['connections','frames','records','wire_bytes','order_comparisons'])}
    return dict(length_definition='Four-byte prefix included. Domain is arithmetic only. Repeated traces excluded from catalog means.',
                unit_probabilities={u:str(v) for u,v in new.items()},results=results,matching_checks=compared,
                one_run_per_version=totals)

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
