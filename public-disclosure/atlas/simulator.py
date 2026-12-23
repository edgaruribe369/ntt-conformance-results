# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run python3 simulator.py > simulator-results.json (SciPy). Synthetic inputs.

Observer knows one public policy, the actual syndrome s=Hx, a center j
in the same fiber, and a tier t >= HammingDistance(x,j). A tier costs t
units of variable length. Constant headers and payload costs are excluded.
An ideal dealer binds x once and sends fresh authenticated shares to two
honest noncolluding parties. We compare the public view and each *one*
party's view separately. Both parties together can recover x. This is an
information-theoretic transcript exercise, not a proof of knowledge.

Public signed fields must be fixed by the policy, reproducible from visible
metadata, or included in the observable tuple. A signature cannot hide
anything in its public projection. No signature, implementation timing,
or network behavior is modeled. The simulator is per public output, with
one invocation, independent layout coins and no state across requests.

The exact minimization uses common submeasures of mass 1-eps. On tier t,
the fraction lambda[t] of possible words compatible with any given center
also equals the fraction of compatible centers per word. Averaging the
matched mass over words gives z[t] <= lambda[t] Q(t). Conversely allocate
Q(t) >= z[t]/lambda[t] uniformly across centers, then match z[t] on the
compatible centers of each word. Send unmatched eps at zero cost. Two
linear constraints suffice. An independent full LP never uses lambda.
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def syndrome(columns, word):
    value = 0
    for i, col in enumerate(columns):
        if (word >> i) & 1:
            value ^= col
    return value


def dealer(columns):
    """Exhaust all inputs and masks on all fibers, including nonzero s."""
    words = range(1 << len(columns))
    image = sorted({syndrome(columns, x) for x in words})
    for x in words:
        s = syndrome(columns, x)
        actual = [Counter() for _ in range(3)]
        simulated = [Counter() for _ in range(3)]
        for r in words:
            share0, share1 = r, r ^ x
            u, v = syndrome(columns, share0), syndrome(columns, share1)
            require(u ^ v == s, "reconstruction")
            actual[0][u, v] += 1
            actual[1][share0, u, v] += 1
            actual[2][share1, u, v] += 1
            # The simulator only sees the output s. r is a fresh local share.
            mask = syndrome(columns, r)
            simulated[1][r, mask, s ^ mask] += 1
            simulated[2][r, s ^ mask, mask] += 1
        for u in image:
            simulated[0][u, u ^ s] = len(words) // len(image)
        require(actual == simulated, "joint view differs from simulator")
    return {"fibers": len(image), "input_mask_pairs": len(words)**2,
            "exact_view_histogram_matches": 3 * len(words)}


def vertices(coverage, eps):
    """Exact vertex enumeration for mass 1-eps and cost in tier units."""
    keep = 1 - eps
    for t, p in enumerate(coverage):
        if keep <= p:
            yield {t: keep}
    for i, j in combinations(range(len(coverage)), 2):
        a, b = coverage[i], coverage[j]
        if a < keep < b:
            zi = (1 - keep / b) / (1 / a - 1 / b)
            yield {i: zi, j: keep - zi}


def witness(words, coverage, eps):
    """Construct the real and simulator distributions using exact rationals."""
    def cost(row):
        return sum(t * w for t, w in row.items())

    z = min(vertices(coverage, eps), key=cost)
    n = len(words)
    q = {t: w / coverage[t] for t, w in z.items()}
    q[0] = q.get(0, F(0)) + 1 - sum(q.values())
    public = {(j, t): w/n for t, w in q.items() for j in words}
    require(min(public.values()) >= 0 and sum(public.values()) == 1, "center law")
    for x in words:
        real = {(j, t): (z.get(t, 0) / (coverage[t] * n)
                         if (x ^ j).bit_count() <= t else F(0))
                for j, t in public}
        real[x, 0] += eps
        require(min(real.values()) >= 0 and sum(real.values()) == 1, "row law")
        require(cost(z) == sum(t * w for (_, t), w in real.items()), "expected cost")
        # Extremal events in each sign direction, equivalent to TV <= eps.
        for first, second in [(real, public), (public, real)]:
            excess = sum(max(first[m] - second[m], 0) for m in public)
            require(excess <= eps, "observable projection fails TV bound")
    return cost(z), {str(t): str(w) for t, w in z.items() if w}


def full_lp(words, width, eps):
    """One separate row P_x per x plus a single Q. No orbit reduction.

    Variables are P, Q, D, C. Minimize C subject to support, row sums,
    +/- (P_x - Q) <= D_x, sum D_x <= 2 eps and E_{P_x} t <= C.
    """
    meta = [(j, t) for j in words for t in range(width + 1)]
    n, m = len(words), len(meta)
    count = n * m
    lengths = np.array([t for _, t in meta])
    allowed = np.array([[(j ^ x).bit_count() <= t for j, t in meta] for x in words])
    ident = sparse.eye(count)
    tile = sparse.vstack([sparse.eye(m)] * n)
    sums = sparse.kron(sparse.eye(n), np.ones((1, m)))
    costs = sparse.kron(sparse.eye(n), lengths[None, :])
    ub = sparse.bmat([[ident, -tile, -ident, None],
                      [-ident, tile, -ident, None],
                      [None, None, sums, None],
                      [costs, None, None, -np.ones((n, 1))]], format="csr")
    rhs = np.r_[np.zeros(2 * count), np.full(n, 2 * float(eps)), np.zeros(n)]
    eq = sparse.hstack([sparse.block_diag([sums, np.ones((1, m))]),
                        sparse.csr_matrix((n + 1, count + 1))], format="csr")
    obj = np.r_[np.zeros(2 * count + m), 1.]
    bounds = [(0, int(ok)) for ok in allowed.ravel()] + [(0, None)] * (count + m + 1)
    fit = linprog(obj, ub, rhs, eq, np.ones(n + 1), bounds, method="highs")
    require(fit.success, fit.message)
    p = fit.x[:count].reshape(n, m)
    q = fit.x[count:count + m]
    tol = 1e-7
    require(fit.x.min() >= -tol and np.max(np.abs(eq @ fit.x - 1)) <= tol, "LP masses")
    require(np.abs(p[~allowed]).sum() <= tol, "LP support")
    require((p @ lengths).max() <= fit.fun + tol, "LP cost")
    require(np.abs(p-q).sum(axis=1).max() <= 2 * float(eps) + tol, "LP radius")
    return fit.fun


def run_case(columns):
    width = len(columns)
    words = [x for x in range(1 << width) if syndrome(columns, x) == 0]
    weights = Counter(x.bit_count() for x in words)
    coverage = [F(sum(weights[d] for d in range(t+1)), len(words))
                for t in range(width+1)]
    for j in words:
        require(Counter((x ^ j).bit_count() for x in words) == weights, "balance")
    knots = sorted({1-p for p in coverage} | {F(1)})
    grid = set(knots) | {(a+b)/2 for a, b in zip(knots, knots[1:])}
    grid |= {F(1,8), F(1,4), F(1,2)}
    rows = {}
    for eps in sorted(grid):
        exact, matched = witness(words, coverage, eps)
        observed = full_lp(words, width, eps)
        require(abs(observed - float(exact)) <= 1e-7, (columns, eps, exact, observed))
        rows[str(eps)] = {"cost": str(exact), "matched_mass_by_tier": matched,
                          "lp_cost_8dp": round(observed, 8)}
    return {"columns": columns, "zero_fiber_size": len(words),
            "weight_counts": [weights[d] for d in range(width+1)],
            "coverage": list(map(str, coverage)), "dealer": dealer(columns), "by_epsilon": rows}


def main():
    cases = {name: run_case(columns) for name, columns in [
        ("cube3", [0, 0, 0]), ("even4", [1, 1, 1, 1]),
        ("hamming743", list(range(1, 8)))]}
    require(cases["hamming743"]["weight_counts"] == [1,0,0,7,7,0,0,1], "weights")
    require(cases["cube3"]["by_epsilon"]["1/4"]["cost"] == "4/3", "cube example")
    result = {"scope": "Synthetic. All centers in one public syndrome fiber. t >= Hamming distance. One observer per invocation.",
              "cost": "Minimum worst-case expected variable tier units. Fixed overhead omitted.",
              "lp_abs_tolerance": 1e-7, "lp_matches": sum(len(c["by_epsilon"]) for c in cases.values()),
              "cases": cases}
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
