# SPDX-License-Identifier: MIT
"""Local replication costs. Inputs are offline, with no network calls."""
import csv, json
from pathlib import Path
from itertools import combinations
from functools import cache

def read_sizes():
    table={}
    with open('sizes.csv') as src:
        for row in list(csv.reader(src))[1:]:
            n,u,v,h,a,total=map(int,row)
            assert h==1224*u+1704*v and a+h==total
            table[n,u,v]=total
    return table

def routes(net,root,reverse=False):
    graph={x:set() for x in net['nodes']}
    for i,j in net['edges']:
        graph[i].add(j)
        graph[j].add(i)
    q=[root]
    children={i:[] for i in graph}
    path={root:set()}
    for i in q:
        for j in sorted(graph[i],reverse=reverse):
            if j not in path:
                children[i].append(j)
                q.append(j)
                path[j]=path[i]|{j}
    assert len(q)==len(graph)
    paths=[path[i]|{('end',i)} for i in q[1:]]
    return children,paths

def pair_gain(tree,root,single,pair):
    def visit(v,depth):
        t=[0] if v==root else [0,single-pair]
        for child in tree[v]:
            w=visit(child,depth+1)
            u=[None]*(len(t)+len(w)-1)
            for i,a in enumerate(t):
                for j,b in enumerate(w):
                    if u[i+j] is None or a+b>u[i+j]:
                        u[i+j]=a+b
            t=u
        for k in reversed(range(len(t)-2)):
            t[k]=max(t[k],t[k+2]+depth*(2*single-pair))
        return [a+k*(single-pair) for k,a in enumerate(t)]
    return visit(root,0)[0]

def exact(paths,price,cap,filter_pairs=False):
    n=len(paths)
    options=[[] for _ in paths]
    def cost(g):
        return price(g)*len(set().union(*(paths[i] for i in g)))
    singles=[cost((i,)) for i in range(n)]
    def good(i,j):
        return cost((i,j))<singles[i]+singles[j]
    for k in range(1,cap+1):
        for g in combinations(range(n),k):
            if filter_pairs and not all(good(i,j) for i,j in combinations(g,2)):
                continue
            options[g[0]].append((sum(1<<i for i in g),cost(g)))
    @cache
    def best(mask):
        if not mask:
            return 0
        return min(c+best(mask^m) for m,c in options[(mask&-mask).bit_length()-1]
                   if m&mask==m)
    ans=best((1<<n)-1)
    best.cache_clear()
    return ans

def experiment():
    data=read_sizes()
    print('map,root,tie,kem,payload,solo,pair_saving,best_saving_cap4')
    for f in sorted(Path('data').glob('*.json')):
        net=json.loads(f.read_text())
        for r in net['nodes']:
            for rev in [False,True]:
                tree,paths=routes(net,r,rev)
                for kem in [768,1024]:
                    for n in sorted(set(i for i,_,_ in data)):
                        F=[0]+[data[n,k,0] if kem==768 else data[n,0,k] for k in range(1,5)]
                        solo=F[1]*sum(map(len,paths))
                        saving=pair_gain(tree,r,*F[1:3])
                        best=''
                        if len(paths)<=12 and not rev:
                            price=lambda g:F[len(g)]
                            assert solo-exact(paths,price,2)==saving
                            best=solo-exact(paths,price,4)
                            if F[4]-F[3]==F[3]-F[2]==F[2]-F[1]:
                                assert best==solo-exact(paths,price,4,True)
                                assert saving<=best<=2*saving
                        print(f.stem,r,int(rev),kem,n,solo,saving,best,sep=',')

if __name__=='__main__':
    experiment()
