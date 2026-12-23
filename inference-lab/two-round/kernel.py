# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Fixed-shape single-prompt kernel, exact intent objective only. CPU microbenchmark."""
from train import np,dataset,softmax
from route import require
from time import perf_counter_ns
import math,json

def measure(seed,x):
    d=np.load('run-%d.npz'%seed)
    E,Q,W,B=(d[k] for k in ("E","Q","W","B"))
    root=W[0,:,:10]
    bias=B[0,:10]
    threshold=math.log(15)+1e-12
    def pool(q,emb):
        scores=q@emb.T
        if q.ndim==1:
            a=np.exp(scores-scores.max())
            return (a@emb)/a.sum()
        a=np.exp(scores-scores.max(1,keepdims=True))
        return (a@emb)/a.sum(1,keepdims=True)
    def full(emb,p):
        summary=pool(Q[1:],emb)
        logits=np.einsum('bd,bdk->bk',summary,W[1:])+B[1:]
        # Only the max per domain is needed. log max softmax = -log sum exp(l_i - max).
        rows=p-np.log(np.exp(logits-logits.max(1,keepdims=True)).sum(1))
        g=int(rows.argmax())
        return 15*g+int(logits[g].argmax())
    def kernel(tokens,early):
        emb=E[tokens[tokens!=0]]
        p=pool(Q[0],emb)@root+bias
        if early:
            pair=np.partition(p,-2)
            if pair[-1]-pair[-2]>threshold:
                g=int(p.argmax())
                y=pool(Q[1+g],emb)@W[g+1]+B[g+1]
                return 15*g+int(y.argmax())
        return full(emb,p)

    pred=(softmax(d['root'],axis=1)[:,:,None]*softmax(d['leaves'],axis=-1)).reshape(len(x),-1).argmax(1)
    rng=np.random.default_rng(920+seed)
    records=[]
    for run in range(8):
        indices=rng.permutation(len(x))
        tokens=x[indices]
        row={}
        for early in rng.permutation([False,True]):
            start=perf_counter_ns()
            result=[kernel(z,early) for z in tokens]
            cost=(perf_counter_ns()-start)/len(tokens)/1000
            require(np.array_equal(result,pred[indices]),"decision drift")
            row["guarded" if early else "full"]=round(cost,4)
        if run: records.append(row)
    times={k:float(np.median([row[k] for row in records])) for k in records[0]}
    return dict(passes=records,median_us=times,paired_wins=sum(r['guarded']<r['full'] for r in records),
                agreement=int(len(x)),ratio=times['full']/times['guarded'])

if __name__=='__main__':
    x=dataset()[0][2][0]
    print(json.dumps({'scope':'CPU one thread. Time per request in microseconds. Both paths include the same embedding and root. No tokenization, I/O or training. Seven shuffled paired passes after one warmup, all 4500 examples.',
                      'runs':{s:measure(s,x) for s in (17,41,79)}},indent=2))
