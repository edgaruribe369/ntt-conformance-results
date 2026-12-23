# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Batched conditional head evaluations on a fitted CLINC150 test distribution.

Train the sibling two-round router for seeds 17, 41 and 79 first. Then run
python3 -B live.py | cmp - live-results.json
Use --source only for another trusted checkout with its trained checkpoints.

The trusted worker observes the winning family privately. Its only modeled
output is a triple of binary counts. References come from independent draws
with replacement in the fitted pools. No tool execution or network calls.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import comb, sqrt
import json
import os
from pathlib import Path
from random import Random

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import softmax
from triple import law, plan, release

M, D = 10, 15
REPEATS = 16
SEED = 20261222
POLICIES = ('distinct', 'joint')
PATTERNS = tuple(''.join(x) for x in product("AB", repeat=3))


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


@lru_cache(None)
def coefficients():
    """Exhaust the paired experiment, sharing live and reference observations.

    Group by powers in the two Bernoulli probabilities. Each of the eight
    label patterns has the same mean saving. Averaging their second moments
    therefore gives the correct variance for the balanced block design.
    """
    first, second = defaultdict(F), defaultdict(F)
    for labels in PATTERNS:
        a = labels.count('A')
        for values in product(range(2), repeat=9):
            x, ra, rb = values[:3], values[3:6], values[6:]
            r = sum(x[i] for i in range(3) if labels[i]=='A')
            s = sum(x)-r
            i, j = sum(ra)+r, sum(rb)+s
            key = (a,i,j)
            base = sum(x[l]*(rb[l] if labels[l]=='A' else ra[l]) for l in range(3))
            for pair,w in plan(a,i,j)[r,s].items():
                d = (M-1)*(sum(pair)-base)
                first[key] += d*w
                second[key] += d*d*w
    return [(k, first[k]/8, second[k]/8) for k in first]


def expected(p, q):
    """Expected low outputs in a block, before the realized draws."""
    def binom(x, k):
        return comb(3, k)*x**k*(1-x)**(3-k)
    mean = sum(binom(p, i)*binom(q, j)*law(i, j, k)*k
               for i, j, k in product(range(4), repeat=3))
    first = second = F()
    for (a,i,j),u,v in coefficients():
        w = p**i*(1-p)**(3+a-i)*q**j*(1-q)**(6-a-j)
        first += u*w
        second += v*w
    check(first == (M-1)*(mean-3*p*q), 'paired expectation')
    check(second >= first**2, 'paired variance')
    return {'distinct': 3*p*q, 'joint': mean, 'variance': second-first**2}


def probe(model, params, tokens, temp, prob, order, rows, rank):
    groups = order[rows, rank]
    leaves = model.head(params, tokens[rows], groups+1)[0]
    cond = softmax(leaves/temp, axis=1)
    ix = cond.argmax(axis=1)
    score = prob[rows, groups] * cond[np.arange(len(rows)), ix]
    return score, groups*D + ix


def worker(model, params, tokens, temp, lows, target, jobs, rng):
    """Run the one-or-ten router, then compute extra scores for each policy."""
    n = len(tokens)
    root = model.head(params, tokens, np.zeros(n, int))[0][:, :M]
    p = softmax(root/temp, axis=1)
    order = np.argsort(-p, axis=1, kind='stable')
    value, answer = probe(model, params, tokens, temp, p, order, np.arange(n), 0)
    low = p[np.arange(n), order[:, 1]] < value-1e-13
    high = np.flatnonzero(~low)
    counts = np.ones(n, int)
    if len(high):
        for rank in range(1, M):
            v, a = probe(model, params, tokens, temp, p, order, high, rank)
            win = ((v > value[high]) | ((v == value[high]) & (a < answer[high])))
            value[high[win]] = v[win]
            answer[high[win]] = a[win]
            counts[high] += 1
    check(np.array_equal(answer, target), 'live prediction drift')
    check(np.array_equal(low, lows), 'one-head certificate')
    check(np.array_equal(counts, np.where(low, 1, M)), 'worker counts')
    output = {k: [] for k in POLICIES}
    for j, (pair, labels, ra, rb) in enumerate(jobs):
        loc = slice(3*j, 3*j+3)
        gs = (answer[loc]//D).tolist()
        check(gs == [pair[int(g == 'B')] for g in labels], 'predicted family')
        x = low[loc].astype(int).tolist()
        output['joint'].extend(release(labels, x, ra, rb, rng))
        output['distinct'].extend(
            bit*(rb[i] if labels[i]=='A' else ra[i]) for i, bit in enumerate(x))
    stats = {'binary_heads': int(counts.sum()), 'live_low': int(low.sum())}
    for name, bits in output.items():
        y = np.array(bits, int)
        check(np.all((0 <= y) & (y <= low)), 'invalid padding')
        dummy = np.flatnonzero(low & (y == 0))
        measured = counts.copy()
        if len(dummy):
            for rank in range(1, M):
                score, _ = probe(model, params, tokens, temp, p, order, dummy, rank)
                check(np.all(score < value[dummy]), 'invalid skipped head')
                measured[dummy] += 1
        check(np.array_equal(measured, np.where(y, 1, M)), 'released counts')
        check(np.array_equal(answer, target), 'padded prediction drift')
        stats[name+'_low'] = int(y.sum())
        stats[name+'_heads'] = int(measured.sum())
        stats[name+'_dummy'] = int(measured.sum()-counts.sum())
    return stats


def audit(model, params, tokens, roots, leaves, temp, seed):
    p = softmax(roots/temp, axis=1)
    joint = p[:, :, None]*softmax(leaves/temp, axis=2)
    answer = joint.reshape(len(tokens), -1).argmax(1)
    counts = (p >= joint.max((1,2))[:, None] - 1e-13).sum(1)
    low = counts == 1
    groups = answer//D
    pools = [np.flatnonzero(groups == i).tolist() for i in range(M)]
    check(all(pools), 'empty group')
    rates = [F(int(low[ids].sum()), len(ids)) for ids in pools]
    draw = Random(SEED*10000+100*seed+temp)
    coins = Random(SEED*10000+100*seed+temp+20)
    ids, jobs = [], []
    theory = dict.fromkeys((*POLICIES,'variance'), F(0))
    for pair in combinations(range(M), 2):
        a, b = pair
        costs = expected(rates[a], rates[b])
        for k in theory:
            theory[k] += costs[k]*len(PATTERNS)*REPEATS
        for labels in PATTERNS:
            for _ in range(REPEATS):
                refs = [[int(low[draw.choice(pools[g])]) for _ in range(3)] for g in pair]
                ids.extend(draw.choice(pools[a if g=='A' else b]) for g in labels)
                jobs.append((pair, labels, *refs))
    check(len(ids)==3*len(jobs)==3*45*8*REPEATS, 'size')
    stats = dict(blocks=len(jobs), requests=len(ids), checked_decisions=0)
    for start in range(0,len(jobs),64):
        batch = jobs[start:start+64]
        idx = ids[3*start:3*(start+len(batch))]
        m = worker(model, params, tokens[idx], temp, low[idx], answer[idx], batch, coins)
        stats['checked_decisions'] += len(idx)
        for key,z in m.items():
            stats[key] = stats.get(key,0)+z
    for k in POLICIES:
        check(stats[k+'_heads']==M*len(ids)-(M-1)*stats[k+'_low'], 'sum identity')
    stats['physical_heads'] = stats['binary_heads']+sum(stats[k+'_dummy'] for k in POLICIES)
    stats['saved_heads'] = stats['distinct_heads']-stats['joint_heads']
    return dict(seed=seed, temperature=temp, pool_size=list(map(len,pools)),
                pool_low=[int(low[x].sum()) for x in pools], observed=stats), theory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path,
                        default=Path(__file__).resolve().parent.parent/'two-round')
    directory = parser.parse_args().source.resolve()
    spec = spec_from_file_location('router_train', directory/'train.py')
    model = module_from_spec(spec)
    spec.loader.exec_module(model)
    (_, _, (tokens, _)), vocab = model.dataset()
    check(tokens.shape==(4500,36), 'test shape')
    def summarize(e,n):
        h = {k: M*n-(M-1)*e[k] for k in POLICIES}
        d = {k+'_heads':round(float(h[k]),7) for k in POLICIES}
        d.update({k+'_low':round(float(e[k]),7) for k in POLICIES})
        d['saved_heads'] = round(float(h['distinct']-h['joint']),7)
        d['saving_sd'] = round(sqrt(float(e['variance'])),7)
        return d
    runs, means = [], []
    for seed in (17,41,79):
        with np.load(directory/f'run-{seed}.npz',allow_pickle=False) as ckpt:
            params = tuple(ckpt[k] for k in ('E','Q','W','B'))
            check(params[0].shape==(vocab,64), 'embedding dimensions')
            roots, leaves = model.inference(params,tokens)
            check(np.allclose(roots,ckpt['root'],rtol=0,atol=1e-10) and
                  np.allclose(leaves,ckpt['leaves'],rtol=0,atol=1e-10), 'checkpoint')
        for temp in (1,2,4,8):
            row,e = audit(model,params,tokens,roots,leaves,temp,seed)
            row['expected'] = summarize(e,row['observed']['requests'])
            runs.append(row)
            means.append(e)
    totals = {}
    for t in (1,2,4,8,'primary','sensitivity'):
        ts = {'primary':(1,2),'sensitivity':(4,8)}.get(t,(t,))
        keep = [i for i,r in enumerate(runs) if r['temperature'] in ts]
        m = {k:sum(runs[i]['observed'][k] for i in keep) for k in runs[0]['observed']}
        e = {k:sum(means[i][k] for i in keep) for k in means[0]}
        totals[str(t)] = dict(observed=m, expected=summarize(e,m['requests']))
    return dict(scope='Offline fitted-law replay on CLINC150 test requests. The same 4500 source rows are reused across seeds, temperatures and draws. Counts exclude root, pool construction, archived references and exhaustive audit. Binary one-or-ten work is physically shared, both sets of dummy heads executed separately. No timing or independent field replication.',
                sampling='Uniform unordered predicted-family pairs. Each ordered label triple repeated equally. Draw each live row and each reference independently with replacement within its empirical family. The two policies share the same inputs and references. Seeded coins for reproducibility only.',
                expectation='Exact fitted Bernoulli-law sums before rounding. Positive savings mean fewer conditional heads under the joint policy. The SD describes paired resampling variation under those fixed fitted rates, not population uncertainty. No privacy inference from the simulated frequencies.',
                design='Temperatures 1 and 2 are primary. Temperatures 4 and 8 are exploratory sensitivity checks chosen after reviewing the initial workload.',
                groups=list(model.read('domains.json')), pool_size_per_seed_and_temperature=4500,
                pairs_per_run=45, patterns=list(PATTERNS), repeats=REPEATS, replay_seed=SEED,
                totals=totals, runs=runs)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
