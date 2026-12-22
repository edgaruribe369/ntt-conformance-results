# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Train a small top-2 character mixture on Tiny Shakespeare. No model downloads."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np

CORPUS = "86c4e6aa9db7c042ec79f339dcb96d42b0075e16b8fc2e86bf0ca57e2dc565ed"
SEEDS = (101, 211, 307)
CTX, EMB, DIM, EXP, VOC = 16, 16, 64, 6, 65
BATCH, STEPS = 512, 1200


def corpus(path):
    b = Path(path).read_bytes()
    if sha256(b).hexdigest() != CORPUS:
        raise ValueError("expected pinned Tiny Shakespeare input")
    return np.unique(np.frombuffer(b, dtype=np.uint8), return_inverse=True)[1]


def windows(raw):
    v = np.lib.stride_tricks.sliding_window_view(raw, CTX+1)
    return v[:, :-1], v[:, -1]


def initialize(rng):
    def param(*shape, std):
        return rng.normal(0, std, shape).astype('f')
    return dict(emb=param(VOC, EMB, std=.2), hidden=param(CTX*EMB, DIM, std=.0625),
                bias=np.zeros(DIM, 'f'), router=param(EXP, DIM, std=.09),
                expert=param(DIM, EXP*VOC, std=.12))


def features(w, x):
    inputs = w["emb"][x].reshape(len(x), -1)
    h = np.tanh(inputs @ w["hidden"] + w["bias"])
    z = (h @ w["expert"]).reshape(-1, EXP, VOC)
    return inputs, h, z


def gate(h, router):
    score = h @ router.T
    ids = np.argsort(-score, axis=1, kind="stable")[:, :2]
    a = np.arange(len(h))
    p = 1/(1+np.exp(score[a, ids[:, 1]]-score[a, ids[:, 0]]))
    return ids, p


def combine(z, ids, p):
    a = np.arange(len(p))
    return p[:, None]*z[a, ids[:, 0]] + (1-p[:, None])*z[a, ids[:, 1]]


def loss_grad(w, x, y):
    inp, h, z = features(w, x)
    ix, p = gate(h, w["router"])
    a = np.arange(len(p))
    logits = combine(z, ix, p)
    logits -= logits.max(1, keepdims=True)
    prob = np.exp(logits)
    prob /= prob.sum(1, keepdims=True)
    loss = -np.log(prob[a, y]).mean()
    prob[a, y] -= 1
    prob /= len(p)
    # The derivative is valid inside the current strict top-two region.
    dscore = p*(1-p)*((z[a, ix[:, 0]]-z[a, ix[:, 1]])*prob).sum(1)
    ds = np.zeros((len(p), EXP), dtype=h.dtype)
    ds[a, ix[:, 0]], ds[a, ix[:, 1]] = dscore, -dscore
    dz = np.zeros_like(z)
    dz[a, ix[:, 0]] = prob*p[:, None]
    dz[a, ix[:, 1]] = prob*(1-p[:, None])
    dz = dz.reshape(len(p), -1)
    dh = (dz @ w["expert"].T + ds @ w["router"]) * (1-h*h)
    de = (dh @ w["hidden"].T).reshape(-1, EMB)
    # Pool the contributions to every token's embedding.
    demb = np.stack([np.bincount(x.ravel(), weights=v, minlength=VOC)
                     for v in de.T], axis=1).astype(h.dtype)
    return loss, dict(emb=demb, hidden=inp.T @ dh, bias=dh.sum(0),
                      router=ds.T @ h, expert=h.T @ dz)


def fit(data, seed):
    rng = np.random.default_rng(seed)
    x, y = windows(data[:1_000_000])
    w = initialize(rng)
    m, v = ({k: np.zeros_like(t) for k, t in w.items()} for _ in range(2))
    losses = []
    for t in range(1, STEPS+1):
        ii = rng.integers(len(x), size=BATCH)
        loss, gradients = loss_grad(w, x[ii], y[ii])
        lr = .004 if t <= 900 else .0015
        for key, dw in gradients.items():
            m[key] = .9*m[key]+.1*dw
            v[key] = .999*v[key]+.001*dw*dw
            w[key] -= (lr/(1-.9**t))*m[key]/(np.sqrt(v[key]/(1-.999**t))+1e-8)
        losses.append(float(loss))
    return w, [round(float(np.mean(losses[i:i+100])), 7) for i in range(0, STEPS, 100)]


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("corpus", type=Path)
    ap.add_argument("out", type=Path, help="New directory under your control")
    ap.add_argument("--seed", type=int, choices=SEEDS)
    args = ap.parse_args()
    data = corpus(args.corpus)
    args.out.mkdir(mode=0o700)
    for seed in ([args.seed] if args.seed else SEEDS):
        begin = perf_counter()
        params, trace = fit(data, seed)
        np.savez(args.out/f"{seed}.npz", **params)
        report = dict(seed=seed, input_sha256=CORPUS, train_nats_per_100_steps=trace,
                      parameters=sum(x.size for x in params.values()), steps=STEPS,
                      batch_size=BATCH, numpy=np.__version__)
        (args.out/f"{seed}.json").write_text(json.dumps(report, indent=2)+"\n")
        print(seed, "training blocks", trace, "seconds", round(perf_counter()-begin, 1), flush=True)
