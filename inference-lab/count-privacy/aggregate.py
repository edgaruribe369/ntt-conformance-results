# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Regenerate the two split count tables. No texts or per-request logits emitted."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import softmax

def summarize(d,prefix,t):
    p=softmax(d[prefix+'root']/t,axis=1)
    q=softmax(d[prefix+'leaves']/t,axis=2)
    scores=p*q.max(axis=2)
    pred=scores.argmax(axis=1)
    upper=scores.max(axis=1)[:,None]
    count=(p>=upper-1e-13).sum(axis=1)
    if not np.array_equal(count,(p>=upper).sum(axis=1)):
        raise ArithmeticError("near cutoff")
    return np.bincount(pred*10+count-1,minlength=100).reshape(10,10).tolist()

def generate(source):
    by={}
    for seed in (17,41,79):
        with np.load(source / f'run-{seed}.npz',allow_pickle=False) as d:
            by[seed]={t:{'validation':summarize(d,'v',t),
                         'test':summarize(d,'',t)} for t in [1,2]}
    return {'description':'Two Rounds classifier. Rows in predicted domain order. Columns 1 through 10 conditional evaluations. Splits are reused across seeds and temperatures.',
            'domains':list(json.loads((source/'data/domains.json').read_text())),
            'by_seed_and_temperature':by}

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/'two-round')
    print(json.dumps(generate(parser.parse_args().source),indent=2))
