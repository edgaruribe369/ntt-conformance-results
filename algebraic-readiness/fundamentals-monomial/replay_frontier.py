# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimal gate antichains from pinned measured matrix/public structural input.
Independent direct phase-vector predecessor oracle; no rollout or live testing."""
from pathlib import Path
import sys,json,argparse
from functools import reduce
from operator import and_
from monomial import frontier,witness
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'fundamentals-replay'))
from replay import input_data,model,independent_axis_oracle

def mk_decrements(candidates):
    out=[]
    for cand in candidates:
        flags={p:a for a,_,p in cand}; dec={}
        for p in flags:
            neighbors=(p[:i]+(x-1,)+p[i+1:] for i,x in enumerate(p) if x>0)
            dec[p]=tuple(flags[q] for q in neighbors if q in flags)
        out.append(dec)
    return out

def mask(pa,pb):
    return sum(((1<<p)-1)<<(4*i+2*a) for a,axis in enumerate((pa,pb)) for i,p in enumerate(axis))

def oracle(candidates,dec,hard):
    """Legal one-stage decrements characterize minimality in the ideal lattice.
    Direct phase-vector tables compute future rows, not exits / monomial lcm.
    """
    L,R=candidates; right_terminal=R[-1][0];left_terminal=L[-1][0]
    left=[(a,p) for a,_,p in L if not a&right_terminal&hard]
    right=[(b,p) for b,_,p in R if not b&left_terminal&hard]
    minima=set();count=0
    for a,pa in left:
        ah=a&hard
        da=dec[0][pa]
        for b,pb in right:
            if ah&b:continue
            count+=1
            bh=b&hard
            if any(not d&bh for d in da):continue
            if any(not d&ah for d in dec[1][pb]):continue
            minima.add(mask(pa,pb))
    return count,minima,len(left)*len(right)

def run(migration):
    topo,mat,sha=input_data(migration)
    edges,services,parents,rows,cost=model(topo,mat)
    legal,candidates,_=independent_axis_oracle(edges,services,rows,cost)
    dec=mk_decrements(candidates); out=[]
    for pct in (0,5,10,20,25,50):
        for strict in (False,True):
            hard=[j for j,r in enumerate(rows) if (strict and r['mask']<pct) or (r['mask']>=pct and not r['measured']['joint'])]
            exits=[rows[j]['exit'] for j in hard]
            gens,peak=frontier(parents,exits)
            # Oracle works on original local observations, not exit reduction.
            count,mins,considered=oracle(candidates,dec,sum(1<<j for j in hard))
            assert set(gens)==mins,(pct,strict,len(gens),len(mins))
            certs=[witness(g,parents,exits) for g in gens];assert all(c is not None for c in certs)
            out.append({'mask_pct':pct,'strict':strict,'known_or_strict_rows':len(exits),
                        'feasible_gates':count,'candidate_pairs':considered,
                        'minimal_gates':len(gens),'peak_generator_count':peak,
                        'core_size':reduce(and_,gens).bit_count() if gens else None,
                        'min_size':min((g.bit_count() for g in gens),default=None),
                        'max_size':max((g.bit_count() for g in gens),default=None),
                        'maximal_event_witnesses':sum(len(c) for c in certs),
                        'generators':list(gens)})
            print(pct,strict,'gates',count,'minimal',len(gens),'peak',peak,file=sys.stderr)
    return {'model_scope':'pinned TLS measured classes mapped to declared topology; missing evidence is deterministic model, not production', 'inputs':sha,
            'physical_events':len(parents),'legal_axis_states':len(legal),'joint_states':len(legal)**2,'profiles':out}
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--migration',type=Path,default=ROOT.parent/'migration-readiness')
    args=parser.parse_args();print(json.dumps(run(args.migration),indent=2))
