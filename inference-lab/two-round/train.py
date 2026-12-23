# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Train a small two-token attention router with teacher forcing. CPU only.
Dataset by Larson et al. (2019), CC BY 3.0. Original sources stay external.
Fetch public files separately or place data_full.json and domains.json in data/.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import hashlib, json, re, sys
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.special import softmax,log_softmax

REV='828f8093932c8fe6ca7936c3d2e52903b1c523de'
DATA=Path(__file__).resolve().parent/'data'
DIM=64
LIMIT=36
HASHES={'data_full.json':'7a7b26c5f2dfbbf213f3e67d2dd0727e1af545aa','domains.json':'60a74358e52060e60b6128ae4efe679e9d6ba69c'}

def read(name):
    b=(DATA/name).read_bytes()
    if hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()!=HASHES[name]:
        raise ValueError('Use the unmodified upstream file at commit '+REV)
    return json.loads(b)

def toks(text):
    w=re.findall(r"[a-z]+|[0-9]+",text.lower())
    return w+[a+'_'+b for a,b in zip(w,w[1:])]

def dataset():
    records=read("data_full.json")
    classes=read('domains.json')
    labels=[s for c in classes.values() for s in c]
    assert len(classes)==10 and all(len(x)==15 for x in classes.values())
    freq=Counter(t for text,y in records['train'] for t in toks(text))
    ids={t:i+2 for i,t in enumerate(sorted(t for t,n in freq.items() if n>=2))}
    def split(k):
        items=records[k]
        x=np.zeros((len(items),LIMIT),int)
        y=np.array([labels.index(label) for text,label in items])
        for i,(text,_) in enumerate(items):
            inds=([ids[t] for t in toks(text) if t in ids] or [1])[:LIMIT]
            x[i,:len(inds)]=inds
        return x,y
    return [split(k) for k in ['train','val','test']],len(ids)+2

def head(params,tokens,h):
    E,Q,W,B=params
    emb=E[tokens]
    logits=np.einsum('btd,bd->bt',emb,Q[h])
    logits[tokens==0]=-np.inf
    a=softmax(logits,axis=1)
    pool=np.einsum('bt,btd->bd',a,emb)
    z=np.einsum('bd,bdk->bk',pool,W[h])+B[h]
    z[h==0,10:]=-np.inf
    return z,(emb,a,pool)

def inference(params,x):
    n=len(x)
    scores=[]
    for i in range(11):
        z=np.concatenate([head(params,w,np.full(len(w),i))[0]
                         for w in np.array_split(x,max(1,n//256))])
        scores.append(z[:,:10] if i==0 else z)
    return scores[0],np.stack(scores[1:],axis=1)

def step(params,tokens,target):
    # Each example is scored once at the root and once after its true domain.
    E,Q,W,B=params
    h=np.r_[np.zeros(len(target),int),1+target//15]
    y=np.r_[target//15,target%15]
    x=np.tile(tokens,(2,1))
    z,(emb,a,u)=head(params,x,h)
    grad=softmax(z,axis=1)
    grad[np.arange(len(y)),y]-=1.
    grad/=len(y)
    gu=np.einsum('bk,bdk->bd',grad,W[h])
    gl=a*(np.einsum('btd,bd->bt',emb,gu)-np.sum(gu*u,axis=1,keepdims=True))
    grads=[np.zeros_like(v) for v in params]
    def agg(idx,g,var):
        # Fixed segment sum over repeated token ids.
        idx=idx.reshape(-1)
        vals=g.reshape((len(idx),-1))
        o=np.argsort(idx)
        uniq,starts=np.unique(idx[o],return_index=True)
        var[uniq]=np.add.reduceat(vals[o],starts,axis=0).reshape((len(uniq),*var.shape[1:]))
    agg(x,a[:,:,None]*gu[:,None,:]+gl[:,:,None]*Q[h,None,:],grads[0])
    agg(h,np.einsum('bt,btd->bd',gl,emb),grads[1])
    agg(h,u[:,:,None]*grad[:,None,:],grads[2])
    agg(h,grad,grads[3])
    return grads

def loss(params,x,y):
    p,q=inference(params,x)
    rows=np.arange(len(y))
    return -(log_softmax(p,axis=-1)[rows,y//15]+
             log_softmax(q,axis=-1)[rows,y//15,y%15]).mean()

def train(seed=17,epochs=12):
    (train_set,val,test),V=dataset()
    rng=np.random.default_rng(seed)
    x,y=train_set
    par=[rng.normal(0,.09,size=(V,DIM)), rng.normal(0,.04,size=(11,DIM)),
         rng.normal(0,.09,size=(11,DIM,15)),np.zeros((11,15))]
    v=[np.zeros_like(w) for w in par]
    m=[np.zeros_like(w) for w in par]
    t=0
    best=np.inf
    for epoch in range(epochs):
        for rows in np.array_split(rng.permutation(len(x)),100):
            t+=1
            grads=step(par,x[rows],y[rows])
            for i,g in enumerate(grads):
                m[i]=.9*m[i]+.1*g
                v[i]=.999*v[i]+.001*g*g
                par[i]-=.011*(m[i]/(1-.9**t))/(1e-8+np.sqrt(v[i]/(1-.999**t)))
        value=loss(par,*val)
        print(seed,epoch+1,V,round(value,5),flush=True)
        if value<best:
            best=value
            weights=[z.copy() for z in par]
            chosen=epoch+1
    root,leaves=inference(weights,test[0])
    a,b=inference(weights,val[0])
    return dict(E=weights[0],Q=weights[1],W=weights[2],B=weights[3],epoch=chosen,
                root=root,leaves=leaves,test_y=test[1],vroot=a,vleaves=b,val_y=val[1])

if __name__=='__main__':
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 17
    np.savez_compressed('run-%d.npz'%seed,**train(seed))
