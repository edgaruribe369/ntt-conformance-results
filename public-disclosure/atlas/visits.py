# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two visits with matched one-visit laws, integrated over all supported pairs.

The only data are scikit-learn's local copy of the UCI Optical Recognition
of Handwritten Digits test set. E. Alpaydin and C. Kaynak (1998), CC BY 4.0,
https://doi.org/10.24432/C50P49 . Images are transformed into seven flags.
No source images are distributed. No network calls and no fitted thresholds.
"""
import json
import numpy as np
from sklearn.datasets import load_digits

N = 128
IDX = np.arange(N)
WEIGHT = np.array([int(i).bit_count() for i in IDX])
DIST = WEIGHT[IDX[:, None] ^ IDX[None, :]]
REGIONS = [(0,2,2,6),(1,4,1,4),(1,4,4,7),(3,5,2,6),
           (4,7,1,4),(4,7,4,7),(6,8,2,6)]


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def entropy(p):
    p = p[p > 0]
    return float(-np.dot(p, np.log2(p)))


def control(p):
    # r_i(1-r_i) = c p_i. The stable small root is
    # 2*c*p_i/(1 + sqrt(1 - 4*c*p_i)). Require sum_i r_i = 1.
    lo, hi = 0., 1.
    for _ in range(80):
        c = (lo + hi) / 2
        r = 2*c*p / (1+np.sqrt(1-4*c*p))
        if r.sum() < 1:
            lo = c
        else:
            hi = c
    product = np.outer(r, r)
    np.fill_diagonal(product, 0.)
    return product / product.sum()


def channels():
    allowed = (WEIGHT <= 3)
    near = (DIST == 1) | (DIST == 2)
    joint = (near & allowed[:,None] & allowed[None,:]).astype(float)
    require(joint.sum() == 28*44, "pair count")
    joint /= joint.sum()
    p = joint.sum(axis=1)
    require(np.allclose(p[allowed],np.where(WEIGHT[allowed]<=1,1/44,9/616),
                        rtol=0,atol=1e-14), "marginal")
    laws = {"coordinated":joint,"matched_distinct":control(p),"independent":np.outer(p,p)}
    for name, law in laws.items():
        require(np.max(abs(law.sum(0)-p))<1e-13 and np.max(abs(law.sum(1)-p))<1e-13,name)
        require(law[~allowed,:].sum()+law[:,~allowed].sum()==0,"radius")
        if name != "independent":
            require(not np.trace(law),"duplicate")
    return p,laws


def dataset(threshold=8):
    digits = load_digits()
    x = np.zeros(len(digits.images), dtype=int)
    for i, (a,b,c,d) in enumerate(REGIONS):
        x |= (digits.images[:,a:b,c:d].mean(axis=(1,2)) >= threshold).astype(int) << i
    counts = np.zeros((10,N), dtype=int)
    np.add.at(counts, (digits.target, x), 1)
    require(len(x)==1797 and counts.sum()==1797, "source size")
    return counts


def calculate(law, counts):
    # Each conditional row is a permutation of the offset law.
    labels = counts / counts.sum()
    source = labels.sum(0)
    prior_d = labels.sum(1)
    offsets = IDX[:,None] ^ IDX[None,:]
    matrix = law[offsets[:,:,None], offsets[:,None,:]].reshape(N,-1)
    row = law.sum(1)
    first = row[offsets]
    out = source @ matrix
    single = source @ first
    uniform_out = matrix.mean(0)
    require(np.max(abs(matrix.sum(1)-1))<1e-12,"row normalization")
    require(np.max(abs(out.reshape(N,N).sum(0)-single)) < 1e-12, "joint projection")
    cap = entropy(uniform_out)-entropy(law)
    pair_info = entropy(out)-entropy(law)
    valid = out>0
    gap = np.sum(out[valid] * np.log2(out[valid]/uniform_out[valid]))
    require(abs(cap-pair_info-gap)<1e-11,"capacity certificate")
    def info_digits(channel, mix):
        conditional = (labels/prior_d[:,None]) @ channel
        return entropy(mix)-sum(w*entropy(r) for w,r in zip(prior_d,conditional))
    def rounded(v):
        return round(float(v),10)
    return {k:rounded(v) for k,v in dict(
        expected_flips_per_visit=row@WEIGHT,
        duplicate_probability=np.trace(law),
        pair_entropy_given_features=entropy(law),
        uniform_single_bits=7-entropy(row),
        uniform_pair_bits=cap,
        empirical_single_bits=entropy(single)-entropy(row),
        empirical_pair_bits=pair_info,
        digit_single_bits=info_digits(first,single),
        digit_pair_bits=info_digits(matrix,out),
        empirical_pair_ceiling_gap_bits=gap,
    ).items()}


if __name__ == "__main__":
    p,laws = channels()
    counts = dataset()
    results = {k:calculate(law,counts) for k,law in laws.items()}
    require(abs(results['coordinated']['uniform_pair_bits'] - (7-np.log2(44)))<1e-9,"bound")
    print(json.dumps({
        "scope":"Exact channel enumeration on a finite empirical distribution. Floating arithmetic.",
        "source":"UCI Optical Recognition of Handwritten Digits, sklearn load_digits, 1797 images",
        "regions_row_start_stop_col_start_stop":REGIONS,
        "threshold_inclusive":8,
        "features_observed":int(np.count_nonzero(counts.sum(axis=0))),
        "images":int(counts.sum()),
        "feature_entropy":round(entropy(counts.sum(axis=0)/counts.sum()),10),
        "laws":results,
        "sensitivity":{str(t):{k:calculate(law,dataset(t)) for k,law in laws.items()}
                       for t in (6,10)}},indent=2))
