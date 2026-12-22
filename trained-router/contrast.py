# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare unsigned column thresholds with standard signed per-row grids."""
from fractions import Fraction as F
import json
import argparse
from pathlib import Path
from statistics import median
import numpy as np

from train import corpus, EXP, DIM
from evaluate import Evaluation, encode, decode
from contrast_train import FRESH

METHODS = ("row", "midpoint", "shared", "contrast")


def optimal_column(shifted, step, L, nearest=False):
    """Minimize projected squared error on one shared fixed grid.

    Exact integer comparisons for input floats. The 'shared' control instead
    rounds each column after subtracting its minimum, with half ties down.
    """
    vals = [F(float(w)) for w in shifted]
    scale = F(float(step))
    if scale<=0 or not vals:
        raise ValueError("invalid column")
    den = max([scale.denominator]+[v.denominator for v in vals])
    unit = int(scale * den)
    x = [int((v-min(vals))*den) for v in vals]
    if max(x)>L*unit:
        raise ValueError("grid does not span column")
    pairs = [divmod(v, unit) for v in x]
    cuts = [unit//2] if nearest else sorted(set(r for _,r in pairs))
    def evaluate(t):
        q = tuple(base + int(r>t) for base, r in pairs)
        err = [unit*a-v for a, v in zip(q, x)]
        # n times centered SSE equals the sum over unordered pairs.
        return len(q)*sum(e*e for e in err)-sum(err)**2, q
    return min(evaluate(t) for t in cuts)[1]


def serialize(w, b, method):
    if w.shape!=(EXP,DIM) or b not in (4,6) or method not in METHODS or not np.isfinite(w).all():
        raise ValueError("bad input")
    if method in ("row","midpoint"):
        offset = 0 if method=="row" else (w.max(0)+w.min(0))*.5
        # Width is constant and already supplied by the external format.
        return encode(w-offset, [b]*EXP)[EXP:]
    L = 2**b-1
    span = float(np.ptp(w.astype('d'), axis=0).max())
    step = np.nextafter(np.float32(span/L), np.float32(np.inf)) if span else np.float32(1)
    q = np.array([optimal_column(col, step, L, method=="shared") for col in w.T]).T
    shifts = np.arange(b-1, -1, -1)
    binary = ((q.ravel()[:, None] >> shifts) & 1).astype('uint8')
    return np.array([step],dtype="<f4").tobytes()+np.packbits(binary).tobytes()


def restore(raw, b, method):
    if method not in METHODS or b not in (4,6):
        raise ValueError("unsupported format")
    if method in ("row","midpoint"):
        return decode(bytes([b]*EXP)+raw, [b]*EXP)
    if len(raw)!=4+EXP*DIM*b//8:
        raise ValueError("invalid length")
    step = np.frombuffer(raw, dtype="<f4", count=1)[0]
    if not np.isfinite(step) or step<=0:
        raise ValueError("invalid scale")
    binary = np.unpackbits(np.frombuffer(raw, dtype="uint8", offset=4)).reshape(-1,b)
    q = (binary @ (2**np.arange(b-1,-1,-1))).reshape(EXP,DIM)
    # Subtract the common midpoint for numerical headroom. Never store the offsets.
    return (q.astype('f')-np.float32((2**b-1)/2))*step


def projected_sse(w, other):
    diff = w.astype('d')-other.astype('d')
    return float(np.square(diff-diff.mean(0)).sum())


def evaluate(w, data, seed):
    ev = Evaluation(w, data, 1_083_000, 16_384)
    cal = Evaluation(w, data, 1_000_000, 4096)
    out = {"seed":seed, "fp":ev.measure(ev.ref)}
    for b in (4,6):
        group = {}
        for meth in METHODS:
            payload = serialize(ev.ref, b, meth)
            loaded = restore(payload, b, meth)
            group[meth] = dict(bytes=len(payload), sse=projected_sse(ev.ref, loaded),
                               **ev.measure(loaded))
        # Additional controls motivated by published output-head centering work.
        # The scalar is selected on calibration, never on the scored rows.
        candidates = []
        for alpha in (0., .25, .5, .75, 1., 1.25, 1.5, 2.):
            centered = ev.ref-alpha*ev.ref.mean(0)
            payload = serialize(centered, b, "row")
            loaded = restore(payload, b, "row")
            candidates.append((cal.measure(loaded)["kl"], alpha, loaded))
        for label, (_, a, val) in (("mean", candidates[4]),
                                    ("tuned", min(candidates, key=lambda t:t[:2]))):
            group[label] = dict(bytes=len(payload), alpha=a, sse=projected_sse(ev.ref, val),
                                **ev.measure(val))
        if group["contrast"]["sse"]>group["shared"]["sse"]+1e-7:
            raise ArithmeticError("unexpected objective increase")
        out[str(b)] = group
    return out


def summarize(results):
    stats = {}
    for b in ("4","6"):
        for base in METHODS[:-1]+("mean","tuned"):
            pairs = [(q[b]["contrast"],q[b][base]) for q in results]
            entry = {}
            for metric in ("sse","changed_route","kl","next_disagree","nll_nats"):
                ratios = [a[metric]/r[metric] for a,r in pairs if r[metric]>0]
                entry[metric] = dict(wins=sum(a[metric]<r[metric] for a,r in pairs),
                   ties=sum(a[metric]==r[metric] for a,r in pairs),
                   median_relative_percent=100*(median(ratios)-1) if ratios else None,
                   denominators=len(ratios))
            entry["joint_wins"] = sum(a["kl"]<r["kl"] and a["changed_route"]<r["changed_route"]
                                      for a,r in pairs)
            stats[b+"_"+base] = entry
    return stats


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("corpus", type=Path)
    ap.add_argument("models", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    raw = corpus(args.corpus)
    results = []
    for seed in FRESH:
        with np.load(args.models/f"{seed}.npz", allow_pickle=False) as f:
            row = evaluate(dict(f), raw, seed)
        results.append(row)
    stat = summarize(results)
    with args.output.open("x") as stream:
        json.dump(dict(results=results, comparisons=stat), stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps(stat["6_row"], indent=2))
