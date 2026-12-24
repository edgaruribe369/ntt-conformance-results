# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent verifier of complete envelope tables; no solver imports.

Rejects malformed/tampered local max equations; replays positive policies.
"""
import copy,json,sys

def freeze(x):
    if isinstance(x,list):return tuple(map(freeze,x))
    if isinstance(x,dict):raise ValueError("message objects not supported by certificate schema")
    return x

def require(b,what):
    if not b:raise ValueError(what)

def verify(w):
    require(w["schema"]==1,"schema")
    K=w['kinds'];C=w['cap'];F=w['floor'];L=len(K)
    require(len(C)==len(F)==L and L>0 and all(type(z) is int and z>=0 for z in C+F),"dimensions/caps")
    require(all(k in 'ABC' for k in K),"membership")
    require(len(w['paths'])==len(w['messages'])>0,"scenarios/messages")
    hs=[()];g={():[()]};edges={():set()};pathkeys=[]
    for path,msg in zip(w['paths'],w['messages']):
        require(len(path)==len(msg)==len(w['paths'][0])>0,"horizon")
        h=();q=();key=[]
        for st,m in zip(path,msg):
            d=st['demand'];l=st['low'];u=d if st['high'] is None else st['high'];r=tuple(st['receipt'])
            require(len(r)==L and all(type(z) is int and z>=0 for z in (d,l,u,*r)) and l<=u<=d,"step")
            newh=h+((d,l,u,freeze(m)),)
            q=q+((newh[-1],r),)
            if newh not in g:hs.append(newh);g[newh]=[];edges[newh]=set()
            edges[h].add(newh)
            if q not in g[newh]:g[newh].append(q)
            key.append(newh);h=newh
        pathkeys.append(key)
    ids={h:i for i,h in enumerate(hs)}
    require(len(w['envelopes'])==len(hs),"table count")
    coords={h:[(q,e) for q in g[h] for e in range(L)] for h in hs}
    A={h:[i for i,c in enumerate(coords[h]) if K[c[1]]=='A'] for h in hs}
    B={h:[i for i,c in enumerate(coords[h]) if K[c[1]]=='B'] for h in hs}
    coord_id={h:{c:i for i,c in enumerate(coords[h])} for h in hs}
    singles={};pairs={};visits=0
    for h in hs[::-1]:
        idx=ids[h];d,l,u=h[-1][:3] if h else (0,0,0)
        candidate={i:[F[e] if h else 0] for i,(_,e) in enumerate(coords[h])}
        pair_terms={(i,j):[0] for i in A[h] for j in B[h]}
        for child in edges[h]:
            def projected(i):
                q,e=coords[child][i]
                return coord_id[h][q[:-1],e],q[-1][1][e],C[e]
            for i,t in enumerate(singles[child]):
                parent,r,c=projected(i)
                require(t<=c,"empty child single box")
                candidate[parent].append(t-r)
            for (i,j),t in pairs[child].items():
                p,r,c=projected(i);z,s,b=projected(j)
                require(t<=c+b,"empty child pair box")
                candidate[p].append(t-r-b)
                candidate[z].append(t-s-c)
                pair_terms[p,z].append(t-r-s)
        post=[max(candidate[i]) for i in range(len(coords[h]))]
        single=[post[i]+(l if K[e]=='A' else d-u if K[e]=='B' else d)
                for i,(_,e) in enumerate(coords[h])]
        pair={(i,j):d+max(*pair_terms[i,j],post[i]+post[j]) for i in A[h] for j in B[h]}
        table=w['envelopes'][idx]
        require(table['single']==single and table['post_single']==post,"single or post equation")
        require(table['pair']==[[pair[i,j] for j in B[h]] for i in A[h]],"pair equation")
        require(all(t<=C[e] for t,(_,e) in zip(single,coords[h])),"empty local single box")
        require(all(t<=C[coords[h][i][1]]+C[coords[h][j][1]] for (i,j),t in pair.items()),"empty local pair box")
        singles[h]=single;pairs[h]=pair;visits+=len(single)+len(pair)
    for ex in w['examples']:
        s=ex['initial'];res=ex['result']
        require(len(s)==L and all(type(v) is int and 0<=v<=c for v,c in zip(s,C)),"initial")
        wanted=all(a<=b for a,b in zip(singles[()],s)) and all(s[i]+s[j]>=v for (i,j),v in pairs[()].items())
        require(res['feasible'] is wanted,"false classification")
        if wanted:
            pol=res['policy'];require(len(pol)==len(hs),"policy length")
            for path,keys in zip(w['paths'],pathkeys):
                v=s[:]
                for st,h in zip(path,keys):
                    x=pol[ids[h]];d=st['demand'];l,u=h[-1][1:3]
                    require(type(x) is int and l<=x<=u,"policy split")
                    debit=[x if k=='A' else d-x if k=='B' else d for k in K]
                    v=[min(c,z+r)-m for c,z,r,m in zip(C,v,st['receipt'],debit)]
                    require(all(a>=b for a,b in zip(v,F)),"policy violates floor")
        else:
            f=res['failure'];require(f[1]==0,"root only")
            if f[0]=='initial-pair':
                _,_,i,j,threshold,value=f
                require(pairs[()][i,j]==threshold and s[i]+s[j]==value<threshold,"false rejection pair")
            else:
                _,_,i,threshold,value=f
                require(f[0]=='initial-single' and singles[()][i]==threshold and s[i]==value<threshold,"false rejection single")
    return len(hs),visits,len(w['examples'])

if __name__=='__main__':
    with open(sys.argv[1] if len(sys.argv)>1 else 'witness.json') as f:w=json.load(f)
    print("verified nodes, cells, example queries:",*verify(w))
    bad=copy.deepcopy(w);bad['envelopes'][0]['pair'][0][0]+=1
    try:verify(bad)
    except ValueError:print("tampered root pair rejected")
    else:raise AssertionError("accepted altered table")
