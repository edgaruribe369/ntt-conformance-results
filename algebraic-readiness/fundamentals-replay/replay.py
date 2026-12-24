# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline replay of measured TLS outcomes on pinned declared dependency graph.
All evidence deletion and costs are modeled. No networking or new TLS runs.
"""
from collections import Counter
from hashlib import sha256
from itertools import product,combinations
from pathlib import Path
import argparse,importlib.util,json,sys
ROOT=Path(__file__).resolve().parent


def load_impl(path):
    spec=importlib.util.spec_from_file_location('prior_solver',path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def input_data(migration):
    paths=(migration/'data/online-boutique.json',migration/'fixture/matrix.json')
    provenance={p.name:sha256(p.read_bytes()).hexdigest() for p in paths}
    topo,mat=(json.loads(p.read_text()) for p in paths)
    return topo,mat['matrix_9x9'],provenance


def model(topo,mat):
    edges=sorted({(r['from'],r['to']) for r in topo['dependencies'] if r['kind']=='modeled-rpc'})
    services=sorted({x for e in edges for x in e})
    ix={s:i for i,s in enumerate(services)}; n=len(services); N=n*4
    # event index: service, axis (0=K,1=A), stage (1 or 2)
    event=lambda s,a,k:4*ix[s]+2*a+k-1
    parents=[set() for _ in range(N)]
    for s in services:
        for a in range(2):
            parents[event(s,a,2)].add(event(s,a,1))
    for u,v in edges:
        for a in range(2):
            parents[event(u,a,2)].add(event(v,a,1))
            parents[event(v,a,2)].add(event(u,a,1))
    # The physical base order is already availability-safe; gated predicates
    # mask K, A, joint evidence but not the tested availability observations.
    rows=[]
    for u,v in edges:
        for c in product(range(3),repeat=4):
            ku,au,kv,av=c
            measured={key:bool(tab[3*ku+au][3*kv+av]) for key,tab in mat.items()}
            reachable=abs(ku-kv)!=2 and abs(au-av)!=2
            assert measured['available']==reachable
            if not reachable:continue
            exits=frozenset(event(service,axis,phase+1)
                       for service,axis,phase in ((u,0,ku),(u,1,au),(v,0,kv),(v,1,av)) if phase<2)
            draw=int.from_bytes(sha256(f'{u}>{v}:{c}'.encode()).digest()[:8],'big')%100
            rows.append({'edge':(u,v),'cell':c,'exit':exits,'measured':measured,'mask':draw})
    # Explicit modeled costs, no observed labor or rollout duration.
    cost=[4 if i%2==0 else 9 for i in range(N)]
    return edges,services,parents,rows,cost


def structural(rows,cl,impl,policy,pct):
    known=[r['red'] for r in rows if r['mask']>=pct and not r['measured'][policy]]
    unknown=[r['red'] for r in rows if r['mask']<pct]
    assert not any(not r for r in known), 'terminal known failure'
    H0=set().union(*(cl[next(iter(r))] for r in known if len(r)==1))
    KR=set(r for r in known if not r&H0)
    KR={r for r in KR if not any(s<r for s in KR)}
    UR=[r for r in unknown if not r&H0]
    # Force H0 explicitly; aggregate identical unknown sets but retain rows
    # in reporting and posterior validation.
    reduced_known=sorted(KR|{frozenset({e}) for e in H0},key=lambda s:tuple(sorted(s)))
    mult=Counter(UR)
    reduced_unknown=sorted(mult,key=lambda s:tuple(sorted(s)))
    profile=lambda xs:{str(k):v for k,v in sorted(Counter(map(len,xs)).items())}
    conflict=lambda sets:{tuple(sorted(e)) for s in sets for e in combinations(s,2)}
    graph=conflict(reduced_known+reduced_unknown)
    cover=impl.vertex_cover(reduced_known+reduced_unknown)
    assert all(set(x)&set(cover) for x in graph)
    result={'policy':policy,'mask_pct':pct,'known_fail_rows':len(known),'masked_observations':len(unknown),
            'raw_known_minimum_sizes':profile(known),'raw_unknown_minimum_sizes':profile(unknown),
            'forced_events':len(H0),'remaining_known_unique_antichains':len(KR),
            'remaining_known_unique_sizes':profile(KR),'remaining_unknown_rows':len(UR),
            'remaining_unknown_minimum_sizes':profile(UR),'remaining_unknown_unique_antichains':len(mult),
            'raw_greedy_cover_size':len(impl.vertex_cover(known+unknown)),
            'reduced_conflict_edges':len(graph),'reduced_greedy_cover_size':len(cover)}
    return result,reduced_known,reduced_unknown,[mult[r] for r in reduced_unknown]


def independent_axis_oracle(edges,services,rows,cost):
    """Directly enumerate all legal phase vectors of ONE axis. The availability
    relation on each edge forbids (0,2)/(2,0), hence axes combine independently.
    Derive the maximum continuation for each local tuple by scanning those
    vectors, not by checking exit sets, min-cut, or poset reachability."""
    n=len(services);ix={s:i for i,s in enumerate(services)}
    edge_idx=[(ix[u],ix[v]) for u,v in edges]
    legal=[p for p in product(range(3),repeat=n)
           if all(abs(p[i]-p[j])!=2 for i,j in edge_idx)]
    # Each stage is encoded by completed transition bits solely to compare
    # componentwise phase order quickly. Max vector formed by componentwise
    # maxima of all legal vectors with the same local projection.
    def encode(p):return sum(((1<<phase)-1)<<(2*i) for i,phase in enumerate(p))
    maxima={}
    for p in legal:
        bits=encode(p)
        for edge,(i,j) in zip(edges,edge_idx):
            key=(edge,p[i],p[j]);maxima[key]=maxima.get(key,0)|bits
    for (edge,a,b),bits in maxima.items():
        i,j=(ix[s] for s in edge)
        p=tuple(((bits>>(2*k))&3).bit_count() for k in range(n))
        assert p[i]==a and p[j]==b
        assert all(abs(p[u]-p[v])!=2 for u,v in edge_idx)
    # Group rows by their directly enumerated maximal continuation. Build for
    # each axis state a bitmap of rows still achievable in the future.
    groups=[{},{}]
    for i,r in enumerate(rows):
        c=r['cell'];edge=r['edge']
        for axis in range(2):
            m=maxima[edge,c[axis],c[axis+2]]
            groups[axis][m]=groups[axis].get(m,0)|(1<<i)
    candidates=[[],[]]
    for p in legal:
        b=encode(p)
        for axis in range(2):
            flags=0
            for m,mask in groups[axis].items():
                if not b&~m:flags|=mask
            val=sum(sum(cost[4*i+2*axis+k] for k in range(stage)) for i,stage in enumerate(p))
            candidates[axis].append((flags,val,p))
    return legal,candidates,maxima


def enumerate_oracle(candidates,rows,policy,pct,prices):
    """Enumerate all pairs of legal axis phase vectors except those provably
    unsafe even when the opposite axis is terminal. Uniform evidence pricing
    allows bit counts. No exit-row oracle or max-flow is used here."""
    hard=sum(1<<i for i,r in enumerate(rows) if r['mask']>=pct and not r['measured'][policy])
    unknown=sum(1<<i for i,r in enumerate(rows) if r['mask']<pct)
    # Terminal vector is last lexicographic legal stage vector. A row viable
    # at terminal remains viable at all smaller gates.
    fullK=candidates[0][-1][0];fullA=candidates[1][-1][0]
    left=[(flags,cost,p) for flags,cost,p in candidates[0] if not (flags&fullA&hard)]
    right=[(flags,cost,p) for flags,cost,p in candidates[1] if not (flags&fullK&hard)]
    best={t:None for t in prices};count=certified=0
    for a,ca,pa in left:
        for b,cb,pb in right:
            both=a&b
            if both&hard:continue
            count+=1
            misses=(both&unknown).bit_count()
            if not misses:certified+=1
            base=ca+cb
            for t in prices:
                val=base+t*misses
                if best[t] is None or val<best[t][0]:
                    best[t]=(val,base,misses,pa,pb)
    return {'candidate_axis_counts':[len(left),len(right)],'candidate_pair_count':len(left)*len(right),
            'feasible_gates':count,'strict_already_certified_gates':certified,
            'minimum_objectives':{str(t):best[t][0] if best[t] is not None else None for t in prices},
            'witness_gate_vectors':{str(t):best[t] for t in prices}}


def evaluate_solution(got,rows,policy,pct,cost,price):
    val,gate=got
    assert gate is not None
    missed=[r for r in rows if not r['red']&gate]
    assert all(r['measured'][policy] or r['mask']<pct for r in missed)
    pending=[r for r in missed if r['mask']<pct]
    hidden_fails=[r for r in pending if not r['measured'][policy]]
    base=sum(cost[e] for e in gate)
    assert base+price*len(pending)==val
    return {'value':val,'prerequisite_cost':base,'pending_count':len(pending),
            'hidden_failure_count':len(hidden_fails),'already_certified':not pending,
            'selected_events':sorted(gate)}


def run(migration,prior):
    impl=load_impl(prior)
    topo,mat,provenance=input_data(migration)
    edges,services,parents,rows,cost=model(topo,mat)
    cl=impl.closure(parents)
    for r in rows:r['red']=impl.reduced([r['exit']],cl)[0]
    legal,candidates,maxima=independent_axis_oracle(edges,services,rows,cost)
    # Independent all-edge maxima check against reduction: each event's
    # membership in maximum continuation must be precisely the complement of
    # the upward closure of the exit antichain (not merely one witness).
    by_event=[(s,a,k) for s in services for a in range(2) for k in (1,2)]
    for r in rows:
        max_state=[]
        for s,a,k in by_event:
            m=maxima[r['edge'],r['cell'][a],r['cell'][a+2]]
            pos=2*services.index(s)+k-1
            max_state.append(bool(m>>pos&1))
        assert all(b==not_hit for b,not_hit in zip(max_state,(not bool(set(r['red'])&cl[e]) for e in range(len(parents)))))
    profiles=[];exact=[]
    # Structure for all policies and predeclared missingness levels. Whole
    # graph optimization is restricted to the joint policy, the most relevant
    # two-axis retirement gate; the single-axis structure is still reported.
    for policy in ('hybrid_kex','pq_auth','joint'):
        for pct in (0,5,10,20,25,50):
            p,K,U,mult=structural(rows,cl,impl,policy,pct)
            profiles.append(p)
            print(policy,pct,'forced',p['forced_events'],'remaining known/unknown',p['remaining_known_unique_antichains'],p['remaining_unknown_rows'],'cover',p['reduced_greedy_cover_size'],file=sys.stderr)
            if policy!='joint' or pct not in (0,5,10,20):continue
            # Fixed pricing cases; first and second transition costs 4,9.
            prices=(1,5,20) if pct in (0,5,10) else (5,)
            oracle=enumerate_oracle(candidates,rows,policy,pct,prices)
            report={'policy':policy,'mask_pct':pct,'independent_oracle':oracle,'solutions':{}}
            for price in prices:
                got,cov,visited,solved=impl.cut_cover(parents,K,U,cost,[price*x for x in mult])
                result=evaluate_solution(got,rows,policy,pct,cost,price)
                assert result['value']==oracle['minimum_objectives'][str(price)],(pct,price,result,oracle)
                report['solutions'][str(price)]={**result,'cover':cov,'branches':visited,'mincut_calls':solved}
                print('exact oracle agrees',pct,price,'cost',result['value'],'pending',result['pending_count'],'hidden fails',result['hidden_failure_count'],'cut calls',solved,file=sys.stderr)
            # The exact sum-product comparison uses compressed rows; duplicate
            # receipt variables all specialize to the same 0 or 1.
            for z,target in ((1,'feasible_gates'),(0,'strict_already_certified_gates')):
                value,width,entries=impl.eliminate(parents,K,U,[1]*len(parents),[z]*len(U))
                assert value==oracle[target],(pct,z,value,oracle[target])
                report['polynomial_elimination_'+target]={'count':value,'width':width,'table_entries':entries}
            exact.append(report)
    return {'scope':'measured synthetic TLS connection classifications assigned to selected declared public edges; rollout and missingness are modeled, no deployed network or vulnerability claim',
            'source_commit':topo['commit'],'file_sha256':provenance,
            'services':services,'edges':edges,'events':[f'{s}/{k}{phase}' for s in services for k in ('K','A') for phase in (1,2)],
            'availability_reachable_rows':len(rows),'raw_exit_minimum_sizes':{str(k):v for k,v in sorted(Counter(len(r['red']) for r in rows).items())},
            'independently_enumerated_single_axis_states':len(legal),'all_physical_joint_ideals':len(legal)**2,
            'modeled_cost_first':4,'modeled_cost_second':9,
            'mask_definition':'first eight bytes SHA256(utf8(f"{u}>{v}:{c}")) modulo 100 < integer mask_pct; c is a Python tuple of four phase integers; only policy evidence is withheld, not availability',
            'structure':profiles,'exact_optimization':exact}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--migration',type=Path,default=ROOT.parent/'migration-readiness')
    p.add_argument('--prior',type=Path,default=ROOT.parent/'fundamentals-prior'/'verify.py')
    args=p.parse_args()
    print(json.dumps(run(args.migration,args.prior),indent=2))
