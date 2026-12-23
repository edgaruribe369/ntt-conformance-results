# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Single-request CPU controls. Results differ by system and load."""
from train import np, dataset, softmax
from route import online,law,require
from time import perf_counter_ns
import json

def run():
    (_,_,(x,y)),_=dataset()
    a=np.load("run-17.npz")
    E,Q,W,B=(a[k] for k in ("E","Q","W","B"))
    rng=np.random.default_rng(2089)
    ids=rng.choice(len(y),size=600,replace=False)
    # Precompute all small policies and warm up the nonlinear heads.
    for n in range(1,11):
        law(n)
    def decide(i,policy,sampler):
        tokens=x[i]
        # identical embedding lookup and root; only the number of second
        # choices and the scheduling overhead differ. Includes attention.
        emb=E[tokens[tokens!=0]]
        def scores(z):
            z=z-z.max(axis=-1,keepdims=True)
            e=np.exp(z)
            return e/e.sum(axis=-1,keepdims=True)
        p=scores((scores(Q[0]@emb.T)@emb)@W[0,:,:10]+B[0,:10])
        def probe(g):
            ii=1+g
            vectors=scores(Q[ii]@emb.T)@emb
            return scores(np.einsum("bd,bdk->bk",vectors,W[ii])+B[ii])
        if policy=='fused':
            mat=scores(Q[1:]@emb.T)@emb
            vals=scores(np.einsum("bd,bdk->bk",mat,W[1:])+B[1:])
            return (p[:,None]*vals).argmax(),10,1
        if policy=='loop':
            vals=np.concatenate([probe(np.array([j])) for j in range(10)])
            return (p[:,None]*vals).argmax(),10,1
        return online(p,probe,0.,policy,sampler)

    names=['fused','cap','serial','top1','minimax','loop']
    times={k:[] for k in names}
    probes={k:[] for k in names}
    preds=(softmax(a['root'],axis=-1)[:,:,None]*softmax(a['leaves'],axis=-1)).reshape(len(y),-1).argmax(1)
    for j in range(8):
        rng.shuffle(ids)
        for kind in rng.permutation(names):
            begin=perf_counter_ns()
            out=[decide(i,kind,rng) for i in ids]
            duration=perf_counter_ns()-begin
            require(np.array_equal([o[0] for o in out],preds[ids]),"timing decisions differ")
            if j>0:
                times[kind].append(round(duration/len(ids)/1000,3))
                probes[kind].append(sum(o[1] for o in out))
    return dict(units='microseconds per request, median over passes; one CPU thread',
                scope='Seed 17, 600 held-out requests, 7 timed passes plus warm-up, T=1, credit=0. Pre-tokenized. Includes embedding, both heads and controller. No I/O.',
                numpy=np.__version__,median={k:float(np.median(v)) for k,v in times.items()},
                times=times,probes=probes)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
