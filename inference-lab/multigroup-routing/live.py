# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Batched conditional head evaluations on a fitted CLINC150 test distribution.

Train the sibling two-round router for seeds 17, 41 and 79 first. Then run
python3 -B live.py | cmp - live-results.json
Use --source only for another trusted checkout with its trained checkpoints.

The trusted worker observes the winning family privately. Its only modeled
output is the ordered binary counts. References come from independent draws
with replacement in the fitted pools. No tool execution or network calls.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations, product
from math import comb, prod
import json
import os
from pathlib import Path
from random import Random

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import softmax
import many
import pair
import balanced
import reduced

M, D = 10, 15
REPEATS = {2: 30, 3: 2}
SEED = 20261222
POLICIES = ('product', 'prefix', 'joint', 'balanced')


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


@lru_cache(None)
def prefix_means(n):
    """Enumerate independent rank permutations in the prefix construction."""
    means = [0]*(n+1)
    paths = 0
    for path in product(permutations(range(n)), repeat=n):
        used = set()
        paths += 1
        for order in path:
            stop = next(i for i,x in enumerate(order) if x not in used)
            used.add(order[stop])
            largest = max(order[:stop+1])
            for k in range(largest+1,n+1):
                means[k] += 1
    result = tuple(F(v, paths) for v in means)
    check(result == {2:(0,F(3,4),2), 3:(0,F(2,3),F(14,9),3)}[n], 'prefix mean')
    return result


def expected(n, rates):
    """Short releases per block in the common fitted group laws."""
    means = prefix_means(n)
    def tail(p, k):
        return sum(comb(n, i)*p**i*(1-p)**(n-i) for i in range(k,n+1))
    prefix = sum((means[k]-means[k-1])*prod(tail(p,k) for p in rates)
                 for k in range(1,n+1))
    joint = pair.expected(rates) if n == 2 else many.expected(rates, profile='first')
    cost = reduced.predicted(n,rates)['reduced_optimum']
    return dict(product=n*prod(rates), prefix=prefix, joint=joint, balanced=n*(10-cost)/9)


def probe(model, params, tokens, temp, prob, order, rows, rank):
    groups = order[rows, rank]
    leaves = model.head(params, tokens[rows], groups+1)[0]
    cond = softmax(leaves/temp, axis=1)
    ix = cond.argmax(axis=1)
    score = prob[rows, groups] * cond[np.arange(len(rows)), ix]
    return score, groups*D + ix


def worker(model, params, tokens, temp, lows, target, jobs, rng, rng_prefix, shape, size, rng_balanced):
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
    for j, (labels, refs) in enumerate(jobs):
        loc = slice(size*j, size*j+size)
        check((answer[loc]//D).tolist() == list(labels), 'predicted family')
        x = low[loc].astype(int).tolist()
        output['product'].extend(bit*prod(refs[g][i] for g in range(M) if labels[i]!=g)
                                 for i, bit in enumerate(x))
        groups = []
        for g in range(M):
            bits = [x[i] for i, h in enumerate(labels) if h == g]
            bits.extend(refs[g][i] for i, h in enumerate(labels) if h != g)
            groups.append([1 if bit else M for bit in bits])
        out = shape(groups, labels, rng_prefix)
        check(len(out) == size and all(v in (1,M) for v in out), 'prefix support')
        output['prefix'].extend(int(v == 1) for v in out)
        if size == 2:
            out = pair.release(labels, x, refs, rng)
        else:
            out = many.release(labels, x, refs, rng, profile='first')
        output['joint'].extend(out)
        output['balanced'].extend(balanced.release(labels,x,refs,rng_balanced))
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


def audit(model, params, tokens, roots, leaves, temp, seed, size, shape):
    p = softmax(roots/temp, axis=1)
    joint = p[:, :, None]*softmax(leaves/temp, axis=2)
    answer = joint.reshape(len(tokens), -1).argmax(1)
    counts = (p >= joint.max((1,2))[:, None] - 1e-13).sum(1)
    low = counts == 1
    groups = answer//D
    pools = [np.flatnonzero(groups == i).tolist() for i in range(M)]
    check(all(pools), 'empty group')
    rates = [F(int(low[ids].sum()), len(ids)) for ids in pools]
    anchor = SEED*1000000+10000*seed+100*temp+10*size
    draw, coins, prefix_coins, balanced_coins = (Random(anchor+i) for i in range(4))
    ids, jobs = [], []
    for labels in product(range(M), repeat=size):
        for _ in range(REPEATS[size]):
            refs = [[int(low[draw.choice(group)]) for _ in range(size)] for group in pools]
            ids.extend(draw.choice(pools[g]) for g in labels)
            jobs.append((labels, refs))
    check(len(ids)==size*len(jobs)==6000, 'size')
    stats = dict(blocks=len(jobs), requests=len(ids), checked_decisions=0)
    for start in range(0,len(jobs),64):
        batch = jobs[start:start+64]
        idx = ids[size*start:size*(start+len(batch))]
        m = worker(model, params, tokens[idx], temp, low[idx], answer[idx], batch,
                   coins, prefix_coins, shape, size, balanced_coins)
        stats['checked_decisions'] += len(idx)
        for key,z in m.items():
            stats[key] = stats.get(key,0)+z
    for k in POLICIES:
        check(stats[k+'_heads']==M*len(ids)-(M-1)*stats[k+'_low'], 'sum identity')
    stats['physical_heads'] = stats['binary_heads']+sum(stats[k+'_dummy'] for k in POLICIES)
    for k in ('product', 'prefix'):
        stats['saved_vs_'+k] = stats[k+'_heads']-stats['joint_heads']
    theory = {k: v*len(jobs) for k,v in expected(size,rates).items()}
    return dict(seed=seed, temperature=temp, slots=size, pool_size=list(map(len,pools)),
                pool_low=[int(low[x].sum()) for x in pools], observed=stats), theory


def load_from(path, name):
    spec = spec_from_file_location(name,path)
    model = module_from_spec(spec)
    spec.loader.exec_module(model)
    return model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parent = Path(__file__).resolve().parent.parent
    parser.add_argument('--source', type=Path, default=parent/'two-round')
    parser.add_argument('--prefix', type=Path, default=parent/'count-privacy'/'padding.py')
    args = parser.parse_args()
    directory = args.source.resolve()
    model = load_from(directory/'train.py', 'router_train')
    shape = load_from(args.prefix.resolve(), 'prefix_padding').shape
    (_, _, (tokens, _)), vocab = model.dataset()
    check(tokens.shape==(4500,36), 'test shape')

    def summarize(e,n):
        h = {k: M*n-(M-1)*e[k] for k in POLICIES}
        d = {k+'_heads':round(float(h[k]),8) for k in POLICIES}
        d.update({k+'_low':round(float(e[k]),8) for k in POLICIES})
        for k in ('product','prefix'):
            d['saved_vs_'+k] = round(float(h[k]-h['joint']),8)
        return d

    runs, means = [], []
    for seed in (17,41,79):
        with np.load(directory/f'run-{seed}.npz',allow_pickle=False) as ckpt:
            params = tuple(ckpt[k] for k in ('E','Q','W','B'))
            check(params[0].shape==(vocab,64), 'embedding dimensions')
            roots, leaves = model.inference(params,tokens)
            check(np.allclose(roots,ckpt['root'],rtol=0,atol=1e-10) and
                  np.allclose(leaves,ckpt['leaves'],rtol=0,atol=1e-10), 'checkpoint')
        for size, temp in product(REPEATS, (1,2,4,8)):
            row,e = audit(model,params,tokens,roots,leaves,temp,seed,size,shape)
            row['expected'] = summarize(e,row['observed']['requests'])
            runs.append(row)
            means.append(e)
    totals = {}
    for size, t in product(REPEATS,(1,2,4,8,'primary','sensitivity')):
        ts = {'primary':(1,2),'sensitivity':(4,8)}.get(t,(t,))
        keep = [i for i,r in enumerate(runs) if r['temperature'] in ts and r['slots']==size]
        m = {k:sum(runs[i]['observed'][k] for i in keep) for k in runs[0]['observed']}
        e = {k:sum(means[i][k] for i in keep) for k in means[0]}
        totals[f'n{size}-{t}'] = dict(observed=m, expected=summarize(e,m['requests']))
    return dict(scope='Offline fitted-law replay using 4500 CLINC150 source rows. Resampled requests across seeds and temperatures are not independent field observations. Conditional heads exclude the root, reference acquisition, pool construction and exhaustive audit. The binary base work is shared, then extra heads are executed separately per method. No latency measurement.',
                sampling='All ten predicted groups. For each ordered label pattern resample each live and reference bit independently with replacement within its empirical group. Each policy uses the same live requests and receives access to the same reference bank. Product, balanced and prefix take only references at slots outside each group. The joint rule can use the full bank.',
                expectation='Expected short releases under the fitted Bernoulli rates, converted to evaluations. Savings compare the joint rule with each named baseline. Positive values mean fewer conditional evaluations. Independent reference blocks are assumed.',
                design='Temperatures 1 and 2 are primary. Temperatures 4 and 8 are exploratory. Each size has a separate resampling stream. Three slots use profile first fixed throughout.',
                groups=list(model.read('domains.json')), pool_size_per_seed_and_temperature=4500,
                repeats_per_ordered_pattern=REPEATS,
                prefix_short_means={n:list(map(str,prefix_means(n))) for n in REPEATS},
                replay_seed=SEED, totals=totals, runs=runs)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
