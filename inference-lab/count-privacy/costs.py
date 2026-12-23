# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Empirical count laws, transfer test, and plug-in sample-size calculations."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.stats import binom
from scipy.optimize import linprog
import json

HERE=Path(__file__).resolve().parent

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def rank(tab):
    mat=[[F(int(x)) for x in row] for row in tab]
    row=0
    for j in range(tab.shape[1]):
        cand=next((i for i in range(row,len(mat)) if mat[i][j]),None)
        if cand is None:continue
        mat[row],mat[cand]=mat[cand],mat[row]
        for i in range(row+1,len(mat)):
            scale=mat[i][j]/mat[row][j]
            mat[i]=[a-scale*b for a,b in zip(mat[i],mat[row])]
        row+=1
    return row

def probs(tab):
    check(min(tab.sum(axis=1))>0,'empty group')
    return tab/tab.sum(axis=1)[:,None]

def fit(tab):
    # Intersect intervals of input CDFs with those of the upper envelope.
    p=probs(tab)
    c=np.cumsum(p,1)
    target=c.min(0)
    lo=np.r_[0.,target[:-1]]
    mass=np.maximum(0,np.minimum(c[:,:,None],target)-np.maximum((c-p)[:,:,None],lo))
    mass=np.triu(mass)
    for i,j in zip(*np.where(p==0)):mass[i,j,j]=1
    k=mass/mass.sum(axis=2,keepdims=True)
    check(np.max(abs(np.einsum("ij,ijk->ik",p,k)-np.diff(target,prepend=0)))<1e-10,'bad map')
    return k

def radius(p):
    g,m=p.shape
    # q, t, L1 auxiliary variables for each group and bin.
    obj=np.zeros(m+1+g*m)
    obj[m]=1
    lines=[];rhs=[]
    for i in range(g):
        ix=m+1+i*m
        a=0*obj;a[m]=-2;a[ix:ix+m]=1
        lines.append(a);rhs.append(0.)
        for j in range(m):
            for s in (1,-1):
                a=0*obj;a[j]=s;a[ix+j]=-1
                lines.append(a);rhs.append(s*p[i,j])
    line=0*obj;line[:m]=1
    lp=linprog(obj,A_ub=np.stack(lines),b_ub=rhs,A_eq=line[None,:],b_eq=[1.],method='highs')
    check(lp.success and abs(np.sum(abs(p-lp.x[:m]),axis=1).max()/2-lp.fun)<1e-7,'TV residual')
    return float(lp.fun)

def summary(v,z):
    check(v.shape==z.shape==(10,10),'shape')
    s=np.flatnonzero(z.sum(axis=0))+1
    r=rank(z)
    check(r==len(s),'full rank assumption')
    p=probs(z)
    raw=F(int(z.sum(axis=0)@np.arange(1,11)),int(z.sum()))
    tails=z[:,::-1].cumsum(1)[:,::-1]
    exact=sum(max(F(int(c),int(d)) for c,d in zip(col,z.sum(axis=1))) for col in tails.T)
    transfer=np.einsum("ij,ijk->ik",p,fit(v))
    results={}
    previous=11
    for n in (1,4,16,64,256,1024,4096):
        val=1.
        for prob in (tails/z.sum(axis=1)[:,None]).T[1:]:
            k=np.arange(n)[:,None]
            cdf=binom.cdf(k,n,prob)
            sf=binom.sf(k,n,prob)
            direct=1-np.prod(cdf,axis=1)
            disjoint=sf[:,0]+(np.cumprod(cdf,axis=1)[:,:-1]*sf[:,1:]).sum(1)
            check(np.max(abs(direct-disjoint))<1e-10,'tail sum')
            val+=float(direct.mean())
        check(float(exact)-1e-10<=val<=previous+1e-10,'ordering')
        previous=val
        results[str(n)]=round(val,10)
    return dict(positive_counts=s.tolist(),rank=r,raw=str(raw),oracle=str(exact),
        blind=int(s[-1]),empirical_radius=round(radius(p),10),
        transferred_radius=round(radius(transfer),10),
        previously_unseen=int(z[v==0].sum()),sampled_means=results)

def main():
    a=json.loads((HERE/'frequencies.json').read_text())['by_seed_and_temperature']
    out={}
    for t in ('1','2'):
        pools=[]
        for seed in a:
            v,z=[np.array(a[seed][t][k]) for k in ('validation','test')]
            check(v.sum()==3000 and z.sum()==4500,'split')
            pools.append((v,z))
            out[t+'-'+seed]=summary(v,z)
        out[t+'-pooled']=summary(*np.sum(pools,axis=0))
    return out
if __name__=='__main__': print(json.dumps(main(),indent=2))
