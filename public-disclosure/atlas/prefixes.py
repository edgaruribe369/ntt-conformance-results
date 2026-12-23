# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite checks for the first two distinct layout releases.

Translation fixes the first center at zero. Each prefix uses the same uniform
hidden binary word. Only the ordered center labels are observable.
"""
from fractions import Fraction
import json
from math import comb, log2


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def volume(b, k):
    return sum(comb(b, j) for j in range(min(b, k)+1))


def parameters(b, r):
    if type(b) is not int or type(r) is not int or not 2 <= r <= b-2:
        raise ValueError("Expected integers with 2 <= r <= b-2")
    return volume(b, r-2), volume(b, r), 2*volume(b-1, r-1)


def direct(b, r):
    """Count intersections over every word and every distinct second center."""
    a, v, m = parameters(b, r)
    n = 1 << b
    weights = [x.bit_count() for x in range(n)]
    first = [w <= r for w in weights]
    inner = [w <= r-2 for w in weights]
    require(sum(first) == v and sum(inner) == a, "Single-ball sizes")
    pairs = [None] * (b+1)
    hits = [0] * n
    centers = 0
    for z in range(1, n):
        d = weights[z]
        count = inside = 0
        for x in range(n):
            if first[x] and weights[x ^ z] <= r:
                count += 1
                inside += int(inner[x])
                if d <= 2:
                    hits[x] += 1
        if pairs[d] is None:
            pairs[d] = (count, inside)
        require(pairs[d] == (count, inside), "Nonradial intersection")
        if d <= 2:
            centers += 1
            require((count, inside) == (m, a), "Wrong inner inclusion")
        else:
            require(count < m, "Unexpected second maximizer")
        # Check F(1) >= F(d) at each endpoint of the admissible tilt interval.
        require((v-a)*(m-count) >= (v-m)*(a-inside), "Tilt at rho")
        require(m >= count, "Tilt at one")
    require(centers == b+comb(b, 2), "Active center count")
    low, high = Fraction(a, v), Fraction(a, m)
    for u in (low, (low+high)/2, high):
        alpha, beta = u/a, (1-u)/(m-a)
        require(alpha*a+beta*(m-a) == 1, "Posterior normalization")
        # Uniform over the individual distance-one and distance-two centers.
        mass = [Fraction(h, centers)*(alpha if inner[x] else beta) for x, h in enumerate(hits)]
        require(sum(mass) == 1, "Mixture normalization")
        for x, px in enumerate(mass):
            target = u/a if inner[x] else (1-u)/(v-a) if first[x] else 0
            require(px == target, "Mixture differs from the proposed first posterior")
        # Averaging translates of this first posterior yields the uniform prior.
        require(all(sum(mass[x ^ y] for y in range(n)) == 1 for x in range(n)),
                "Translation marginal")
    return pairs


def counted(b, r, bins, balls):
    """Independent exact counting by matching t of the d different coordinates."""
    a, v, m = parameters(b, r)
    numerator, denominator = v-m, v-a
    require(numerator*b*(b+1) == denominator*(b-r)*(b-r+1), "Tilt formula")
    previous = (v, a)
    result = [None]
    for d in range(1, b+1):
        c = b-d
        values = []
        for first_radius in (r, r-2):
            total = 0
            for t, multiplicity in enumerate(bins[d]):
                limit = min(first_radius-t, r-d+t, c)
                if limit >= 0:
                    total += multiplicity * balls[c][limit]
            values.append(total)
        count, inside = values
        require((count == m) == (d <= 2), "Strict overlap condition")
        require(inside <= a and count <= m, "Unweighted inequality")
        require(denominator*(m-count) >= numerator*(a-inside), "Weighted inequality")
        # Cross-check the one-coordinate difference identities including endpoints.
        j = (d-1)//2
        dm = da = 0
        if (d-1) % 2 == 0:
            if 0 <= r-j <= c:
                dm = bins[2*j][j] * bins[c][r-j]
            if j > 0 and 0 <= r-j-1 <= c:
                da = bins[2*j][j-1] * bins[c][r-j-1]
        require(previous == (count+dm, inside+da), "One-step difference")
        previous = (count, inside)
        result.append(previous)
    # Number of distance-one or distance-two centers including each outer point.
    centers = b + comb(b, 2)
    for k in (r-1, r):
        hits = sum(comb(k, t)*comb(b-k, d-t)
                   for d in (1, 2) for t in range(d+1) if k+d-2*t <= r)
        require(hits*(v-a) == centers*(m-a), "Outer incidence")
    return result


def examples(b, r):
    a, v, m = parameters(b, r)
    p, q = a/v, a/m
    # Intersection of the two Bernoulli divergence curves.
    balanced = log2((1-p)/(1-q)) / log2(q*(1-p)/(p*(1-q)))
    require(p < balanced < q, "Non-interior equal-regret point")
    rows = {}
    for name, u in (("first_optimal", p), ("midpoint", (p+q)/2),
                    ("equal_regret", balanced), ("second_optimal", q)):
        h1, h2 = (-u*log2(u/a) - (1-u)*log2((1-u)/(size-a)) for size in (v, m))
        r1, r2 = log2(v)-h1, log2(m)-h2
        if name == "equal_regret":
            require(abs(r1-r2) < 1e-12, "Unequal regrets")
        data = dict(u=u, H1=h1, H2=h2, I1=b-h1, I2=b-h2,
                    regret1=max(0, r1), regret2=max(0, r2))
        rows[name] = {key: round(val, 12) for key, val in data.items()}
    return dict(b=b, r=r, A=a, V=v, M=m, frontier=rows)


def run():
    max_b = 64
    bins = [[comb(b, k) for k in range(b+1)] for b in range(max_b+1)]
    balls = [[sum(row[:i+1]) for i in range(len(row))] for row in bins]
    exact = distances = small = centers = center_word_pairs = 0
    for b in range(4, max_b+1):
        for r in range(2, b-1):
            counted_pairs = counted(b, r, bins, balls)
            exact += 1
            distances += b
            if b <= 9:
                require(direct(b, r) == counted_pairs, "Enumeration versus integer formula")
                small += 1
                centers += (1 << b)-1
                center_word_pairs += (1 << b)*((1 << b)-1)
    return dict(model="Uniform X, distinct Y1 and Y2, hidden distances",
                exact_counts=dict(b_range=[4, max_b], radii="2..b-2", parameter_pairs=exact,
                                  center_distances=distances, tilt_endpoints_per_distance=2),
                direct_counts=dict(b_range=[4, 9], radii="2..b-2", parameter_pairs=small,
                                   first_center=0, second_centers=centers,
                                   center_word_pairs=center_word_pairs, posterior_mixtures=3*small),
                units="H = conditional entropy, I = leakage, regret = excess leakage, all in bits",
                examples=[examples(7, 3), examples(8, 2)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
