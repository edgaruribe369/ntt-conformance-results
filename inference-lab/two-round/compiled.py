# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Build and test the bundled CPU kernel using a local C++17 compiler."""
from train import np, dataset, softmax
import ctypes as ct
from pathlib import Path
import json, subprocess, tempfile
from time import perf_counter_ns

def test(run,seed,x):
    d=np.load('run-%d.npz'%seed)
    E,Q,W,B=(np.ascontiguousarray(d[k],dtype='float64') for k in ['E','Q','W','B'])
    if (E.shape[1],Q.shape,W.shape,B.shape,x.shape)!=(64,(11,64),(11,64,15),(11,15),(4500,36)):
        raise ValueError("array sizes")
    pred=(softmax(d['root'],axis=-1)[:,:,None]*softmax(d['leaves'],axis=-1)).reshape(len(x),-1).argmax(1)
    out=np.full(len(x),-1,dtype=np.int32)
    rng=np.random.default_rng(seed*37)
    records=[]
    for repeat in range(12):
        select=rng.permutation(len(x))
        inputs=np.ascontiguousarray(x[select],dtype='int64')
        r={}
        for mode in rng.permutation(2):
            start=perf_counter_ns()
            guards=run(len(x),E.shape[0],int(mode),inputs,E,Q,W,B,out)
            r[['full','guarded'][mode]]=round((perf_counter_ns()-start)/len(x)/1000,5)
            if guards<0 or not np.array_equal(pred[select],out):
                raise ArithmeticError('native result differs')
            if mode: r['guard_exits']=guards
        if repeat: records.append(r)
    med={k:float(np.median([r[k] for r in records])) for k in ('full','guarded')}
    return dict(passes=records,median_us=med,ratio=med['full']/med['guarded'],
                wins=sum(r['full']>r['guarded'] for r in records))

def main():
    (_,_,(x,_)),_=dataset()
    with tempfile.TemporaryDirectory(dir='.') as temp:
        f=Path(temp).resolve()/'test.so'
        options=['g++','-std=c++17','-O3','-march=native','-fPIC','-shared','kernel.cpp']
        subprocess.run(options+['-o',str(f)],check=True)
        run=ct.CDLL(str(f)).run
        def ptr(typ): return np.ctypeslib.ndpointer(dtype=typ,flags='C_CONTIGUOUS')
        run.argtypes=[ct.c_int]*3+[ptr('int64')]+[ptr('float64')]*4+[ptr('int32')]
        run.restype=ct.c_int
        return dict(scope="Native CPU sequential, 4500 shuffled pretokenized prompts, 11 passes plus one warmup. No network, batching across prompts or I/O in timed kernel.",
                    compiler=subprocess.check_output(['g++','-dumpfullversion'],text=True).strip(),
                    flags=options, runs={s:test(run,s,x) for s in (17,41,79)})
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
