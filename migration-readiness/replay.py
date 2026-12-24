# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import json,sys
from pathlib import Path
from itertools import product
from hashlib import sha256
from readiness import Poset,audit
ROOT=Path(__file__).parent
def setup():
    data=json.loads((ROOT/'data/online-boutique.json').read_text())
    m=json.loads((ROOT/'fixture/matrix.json').read_text())['matrix_9x9']
    edges=tuple(sorted({(x['from'],x['to']) for x in data['dependencies'] if x['kind']=='modeled-rpc'}))
    services=tuple(sorted({v for e in edges for v in e}))
    dims=tuple((s,k) for s in services for k in ('K','A'))+(('gate','K'),('gate','A'))
    ids={d:i for i,d in enumerate(dims)}
    stages=(3,)*(len(dims)-2)+(2,2)
    return data,m,edges,services,dims,ids,stages
def matrix(m):
    physical={c:{key:bool(table[3*c[0]+c[1]][3*c[2]+c[3]]) for key,table in m.items()} for c in product(range(3),repeat=4)}
    for c,v in physical.items():
        k,l,a,b=c[0],c[2],c[1],c[3]
        ok=abs(k-l)!=2 and abs(a-b)!=2
        assert v['available']==ok
        assert v['hybrid_kex']==(ok and min(k,l)>=1)
        assert v['pq_auth']==(ok and min(a,b)>=1)
        assert v['joint']==(ok and min(c)>=1)
    return physical
def plans(edges,services,ids):
    K=ids['gate','K'];A=ids['gate','A']
    common={((K,1),(A,1))}
    kg={((ids[s,'K'],1),(K,1)) for s in services}
    ag={((ids[s,'A'],1),(A,1)) for s in services}
    local=set()
    for u,v in edges:
        for kind in ('K','A'):
            i,j=ids[u,kind],ids[v,kind]
            local.update([((i,1),(j,2)),((j,1),(i,2))])
    physical=[ids[s,k] for s in services for k in ('K','A')]
    layer={((ids[u,k],1),(ids[v,k],2)) for k in ('K','A') for u in services for v in services}
    wave={((i,1),(j,2)) for i in physical for j in physical}
    return {'uncoordinated':common,'scoped':common|kg|ag|local,'layer-wave':common|kg|ag|layer,'all-wave':common|kg|ag|wave|{((ids[s,'A'],1),(K,1)) for s in services}}
def scopes(edges,ids,physical,omit=None):
    out=[]
    for u,v in edges:
        base=(ids[u,'K'],ids[u,'A'],ids[v,'K'],ids[v,'A'])
        name=u+'->'+v
        av={c:('PASS' if val['available'] else 'FAIL') for c,val in physical.items() if omit!=(name,c)}
        out.append((name+'/availability',base,av))
        for kind,key in [('K','hybrid_kex'),('A','pq_auth')]:
            d={(c+(g,)):('PASS' if (not g or val[key]) else 'FAIL') for c,val in physical.items() for g in (0,1) if omit!=(name,c)}
            out.append((name+'/'+kind+'-gate',base+(ids['gate',kind],),d))
    return out
def report(pos,scope_con):
    audit_rows=audit(pos,scope_con)
    totals={}
    for row in audit_rows:
        group=row['label'].split('/')[-1];q=totals.setdefault(group,{'pass':0,'fail':0,'hold':0})
        for k in q:q[k]+=row[k]
    return totals, audit_rows
def run():
    data,m,edges,services,dims,ids,stages=setup()
    physical=matrix(m); all_plans=plans(edges,services,ids)
    out={'source':data['commit'],'services':services,'edges':edges,'dimensions':dims,'events':sum(s-1 for s in stages),'total_nominal_joint_states':3**(2*len(services))*4,'scope_policy':'Each edge uses measured 9x9 table as modeled response; actual application links not tested','plans':{}}
    for name,ps in all_plans.items():
        p=Poset.build(stages,ps)
        totals,audit_rows=report(p,scopes(edges,ids,physical))
        weights=[]
        for trial in range(100):
            w={e:(1 if e[0]>=len(dims)-2 else 1+int.from_bytes(sha256(f'{trial}:{dims[e[0]]}:{e[1]}'.encode()).digest()[:2],'big')%5) for e in p.events}
            f=p.finish(w)
            weights.append({'kem_gate':f[ids['gate','K'],1],'auth_gate':f[ids['gate','A'],1],'complete':max(f.values())})
        # Deliberately skewed synthetic stress: one 50-unit first transition,
        # one 50-unit second transition of a nonadjacent service, same axis.
        pairs=[(u,v) for u in services for v in services if u!=v and (u,v) not in edges and (v,u) not in edges]
        stress=[]
        for u,v in pairs:
            w={e:1 for e in p.events};w[ids[u,'K'],1]=50;w[ids[v,'K'],2]=50
            f=p.finish(w)
            stress.append({'slow_first':u,'slow_second':v,'complete':max(f.values()),'kem_gate':f[ids['gate','K'],1],'auth_gate':f[ids['gate','A'],1]})
        out['plans'][name]={'stress_timing_model':stress,'explicit_edges':len(ps),'reachability_relations':sum(x.bit_count() for x in p.after),'totals':totals,'timing_model':weights,'witnesses':[r for r in audit_rows if r['fail'] or r['hold']][:5]}
        print(name,totals,'constraints',len(ps),file=sys.stderr)
        if name!='uncoordinated': assert all(v['fail']==v['hold']==0 for v in totals.values())
    p=Poset.build(stages,all_plans['scoped'])
    example=(edges[0][0]+'->'+edges[0][1],(1,1,1,1))
    totals,rows=report(p,scopes(edges,ids,physical,omit=example));assert sum(v['hold'] for v in totals.values())>0
    out['missing_cell_control']={'omitted':example,'totals':totals,'first':[r for r in rows if r['hold']][0]}
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
