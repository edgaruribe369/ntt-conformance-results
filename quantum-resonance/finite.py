#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Finite conditional binomial sums. No limiting formula is used to rank cells.

Labels of probabilities w,1-w have biases c*a/sqrt(n), c*b/sqrt(n), E a^2=1.
The sign-word score is the log likelihood relative to a fair sign-word.
For each label count the largest scores occupy a piecewise-linear curve
in the selected fair mass. Optimize one common mass across all counts.
The second reported distance allows a separate mass for each count.
"""
import math
import numpy as np

Q = np.longdouble


def fair(m, s):
    """Fair signed-sum mass on an ascending, center-containing step-2 grid."""
    p = np.zeros(len(s), dtype=Q)
    valid = np.abs(s) <= m
    t = s[valid].astype(Q)
    i = np.searchsorted(t, 0)
    x = np.ones(len(t), dtype=Q)
    x[i+1:] = np.cumprod((m-t[i:-1]) / (m+t[i+1:]))
    x[:i] = np.cumprod(((m+t[1:i+1])/(m-t[:i]))[::-1])[::-1]
    p[valid] = x / x.sum()
    return p


def grid(m, parity, bound):
    length = min(m, int(np.ceil(bound)))
    if length % 2 != parity:
        length = length - 1 if length == m else length + 1
    return np.arange(-length, length+1, 2)


def tail(p):
    return np.r_[np.cumsum(p[::-1])[::-1], Q(0)]


def counts(n,w,width):
    if w == Q('0.5'):
        labels = grid(n,n % 2,2*width*math.sqrt(n))
        return (n+labels)//2, fair(n,labels)
    half = width*math.sqrt(n)
    k = np.arange(max(0,math.floor(n*w-half)),min(n,math.ceil(n*w+half))+1)
    i = int((n+1)*w)-k[0]
    odds = w/(1-w)
    ratios = odds*(n-k[:-1])/k[1:]
    weights = np.ones(len(k),dtype=Q)
    weights[i+1:] = np.cumprod(ratios[i:])
    weights[:i] = np.cumprod(1/ratios[:i][::-1])[::-1]
    return k, weights/weights.sum()


def rows(n, c, ratio, lo, hi, width, w):
    a = np.sqrt(1/(w+(1-w)*ratio**2))
    u, v = c*a/np.sqrt(Q(n)), c*a*ratio/np.sqrt(Q(n))
    if not (0 < u < 1 and 0 < v < 1):
        raise ValueError("require both biases in (0,1)")
    h1, h2 = np.arctanh(u), np.arctanh(v)
    t1, t2 = np.log1p(-u*u)/2, np.log1p(-v*v)/2
    ks, weights = counts(n,w,width)
    mx, my = ks[-1], n-ks[0]
    for parity in range(2):
        which = np.flatnonzero(ks % 2 == parity)
        if not len(which):
            continue
        x = grid(mx, parity, mx*u+2*width*math.sqrt(mx))
        y = grid(my, (n-parity)%2, my*v+2*width*math.sqrt(my))
        sx, sy = x*h1, y*h2
        order = np.argsort((sx[:, None]+sy).ravel())[::-1]
        i, j = np.unravel_index(order, (len(x),len(y)))
        score = sx[i]+sy[j]
        for row in which:
            k = ks[row]
            p, q = fair(k, x), fair(n-k, y)
            offset = k*t1+(n-k)*t2
            # Rows and columns outside their legal support have zero mass.
            # The original biased probabilities follow by multiplying by L.
            px, qy = p*np.exp(sx+k*t1), q*np.exp(sy+(n-k)*t2)
            revq, revy = tail(q), tail(qy)
            # Only keep breakpoints in a band containing the optimizer
            # and log L = 0. Sum larger-score cells by conditional tails.
            radius = Q('0.12')*c
            while True:
                left = len(score)-np.searchsorted(score[::-1], radius-offset, side='right')
                right = len(score)-np.searchsorted(score[::-1], -radius-offset)
                # Derive each cutoff from the sorted grid. A binary search
                # per x avoids roundoff at nearly coincident score ties.
                cut = np.searchsorted(sy, radius-offset-sx, side='right')
                ids = np.flatnonzero((cut > 0) & (sx+sy[np.maximum(cut-1,0)] > radius-offset))
                cut[ids] -= 1
                ids = np.flatnonzero((cut < len(y)) & (sx+sy[np.minimum(cut,len(y)-1)] <= radius-offset))
                cut[ids] += 1
                if (len(x)*len(y)-cut.sum()) != left:
                    raise ArithmeticError("inconsistent upper tail")
                f0 = p @ revq[cut]
                mass = p[i[left:right]]*q[j[left:right]]
                if f0 <= lo and f0+mass.sum() >= hi:
                    break
                radius *= 2
            b0 = px @ revy[cut]
            mask = mass > 0
            slope = np.expm1(score[left:right][mask]+offset)
            mass = mass[mask]
            f = f0 + np.cumsum(mass)
            gain = mass*slope
            g = b0-f0 + np.cumsum(gain)
            fixed = b0-f0 + gain[slope>0].sum()
            yield weights[row], f, g, slope, fixed


def evaluate(n, c, ratio, width=5.2, w=0.5):
    """Return q maximizing the common-mass experiment, D, separate-mass D.

    Width determines discarded tails. For the published cases each signed
    sum is retained within at least 2*width*sqrt(length) of both means.
    Results use floating point and are not certified interval bounds.
    """
    c, ratio, w = Q(c), Q(ratio), Q(w)
    if n < 1 or c <= 0 or ratio <= 0 or width < 5 or not 0 < w < 1:
        raise ValueError("invalid experiment")
    center = Q(math.erfc(float(c)/math.sqrt(8))/2)
    delta = Q(0.04)
    while True:
        lo, hi = max(Q('1e-12'), center-delta), min(Q(1)-Q('1e-12'), center+delta)
        records = list(rows(n, c, ratio, lo, hi, width, w))
        initial = sum(w*s[np.searchsorted(f,lo,side='right')] for w,f,g,s,v in records)
        final = sum(w*s[np.searchsorted(f,hi)] for w,f,g,s,v in records)
        if initial >= 0 >= final:
            break
        if delta >= 1:
            raise ArithmeticError("optimizer beyond supported range")
        delta *= 2
    # Sweep downward jumps of the weighted average derivative.
    edges = np.concatenate([f[:-1] for w,f,g,s,v in records])
    drops = np.concatenate([-w*np.diff(s) for w,f,g,s,v in records])
    keep = (edges > lo)&(edges < hi)&(drops > 0)
    edges, drops = edges[keep], drops[keep]
    perm = np.argsort(edges)
    r = np.searchsorted(np.cumsum(drops[perm]), initial)
    z = edges[perm[r]] if r < len(perm) else hi
    total, lower, upper, separate = Q(0), Q(0), Q(0), Q(0)
    for w,f,g,s,v in records:
        idx = np.searchsorted(f,z)
        total += w*(g[idx]+(z-f[idx])*s[idx])
        upper += w*s[idx]
        lower += w*s[np.searchsorted(f,z,side='right')]
        separate += w*v
    if lower > 1e-13 or upper < -1e-13 or total > separate+1e-13:
        raise ArithmeticError("slope or comparison check failed")
    return z, total, separate


def scaled(n, c, value):
    return n*(value-math.erf(c/math.sqrt(8)))/(c*math.exp(-c*c/8)/math.sqrt(2*math.pi))


if __name__ == "__main__":
    print("ratio,n,c,q,D,scaled,separate,scaled_separate")
    for label in ["2", "3", "sqrt2", "3+1/sqrt(n)", "3+4/sqrt(n)"]:
        for n in [100,101,400,401,1600,1601]:
            ratio = {"2":2,"3":3,"sqrt2":np.sqrt(Q(2)),
                     "3+1/sqrt(n)":3+1/np.sqrt(Q(n)),
                     "3+4/sqrt(n)":3+4/np.sqrt(Q(n))}[label]
            z,d,v = evaluate(n,1,ratio)
            print(f"{label},{n},1,{z:.14f},{d:.14f},{scaled(n,1,d):.10f},{v:.14f},{scaled(n,1,v):.10f}")
