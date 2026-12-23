# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check the one-extra-layout asymptotic. Run python3 extra.py > extra-results.json.

Seven uniform bits, hidden distance, hard radius one. Put e=7/8-delta, delta>0.
With at most 17 layouts, the optimal mutual information in bits is
    4 + [3 * 6^(1/3) / ln 2] delta^(4/3) + o(delta^(4/3)).
The same leading term applies to the excess above the unrestricted optimum,
which is 4+O(delta^2). This is an asymptotic assertion, not an exact finite fit.

Why the only relevant menus consist of a perfect code C and one extra word y:
At equality I=4 all posteriors are uniform on balls of size eight. Center
weights w=16 P(Y) therefore sum to one around each input. A positive weight
below one forces another such weight on an intersecting ball, and every word
in their union must be covered at least twice. Distinct balls have at most two
common points. This needs at least 14 redundant incidences, but 17*8-128=8.
Thus every positive weight is one, and these centers partition the inputs.
By finiteness of menus, compactness of channels and continuity, any sequence
approaching 4 has only menus containing such C for sufficiently small delta.
C alone cannot improve the mean, since each input has only one choice.

Let a=P(Y=y). The excess over 4 is average posterior KL to the uniform ball.
Four old balls intersect B(y), each in two points. For these old outputs,
grouping by membership of X in B(y) and using convexity gives a lower term
    (1/4-a) KL(Bern((1/16-a)/(1/4-a)) || Bern(1/4)) ~ 6 a^2 / ln 2.
The extra posterior has contrast q(y)-q(c0) >= r=delta/a, where c0 is the
old center adjacent to y. This follows by counting changes in the probability
of a match. Under the uniform ball the contrast statistic takes +1 and -1
once each and zero six times. Its KL variational lower bound at tilt 4r is
    a [4r^2 - ln((6+exp(4r)+exp(-4r))/8)] / ln 2 ~ 2 delta^2/(a ln 2).
For competitive sequences Pinsker on these two contrasts implies both
a^2 and delta^2/a are O(delta^(4/3)), so a=Theta(delta^(2/3)) and r -> 0.
The sum of the leading expressions is minimized at a=(delta^2/6)^(1/3).
To attain it, transfer probability 16a from the old deterministic assignment
to y throughout B(y), adding 64 delta at x=y and subtracting it at x=c0.
The extra posterior changes by +/-r/2 on that pair. All old pairs lose the
same total mass and their within-pair discrepancy costs only O(delta^2).
The numerical lower terms below apply at each specified extra mass a.
They do not minimize over all masses at finite delta.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json


def require(ok):
    if not ok:
        raise AssertionError("one-extra-layout check failed")


def dec(x):
    return D(x.numerator) / D(x.denominator)


def ball(x):
    return (x,) + tuple(x ^ (1 << i) for i in range(7))


def syndrome(x):
    s = 0
    for i in range(7):
        if x & (1 << i):
            s ^= i+1
    return s


def kl(p, q):
    return sum(dec(v) * dec(v/w).ln() for v, w in zip(p, q) if v) / D(2).ln()


def binary_kl(p, q):
    return kl([p, 1-p], [q, 1-q])


def check(k):
    # Parameterize by a rational contrast to avoid irrational kernel probabilities.
    r = F(1, 2**k)
    a = r*r/6
    delta = a*r
    require(6*a**3 == delta**2)
    e = F(7, 8)-delta
    code = [x for x in range(128) if syndrome(x) == 0]
    y = 1
    extra = ball(y)
    old = {x: c for c in code for x in ball(c)}
    c0 = old[y]
    require(len(code) == 16 and len(old) == 128 and y not in code)
    require(sorted(len(set(ball(c)) & set(extra)) for c in code) == [0]*12 + [2]*4)
    joint = {z: {x: F(0) for x in ball(z)} for z in code + [y]}
    for x in range(128):
        u = 16*a + 64*delta*((x == y) - (x == c0)) if x in extra else F(0)
        require(0 <= u <= 1)
        joint[old[x]][x] = (1-u)/128
        if u:
            joint[y][x] = u/128
    require(all(sum(row.get(x, 0) for row in joint.values()) == F(1, 128)
                for x in range(128)))
    require(sum(row[z] for z, row in joint.items()) == 1-e)
    require(sum(joint[y].values()) == a and (joint[y][y]-joint[y][c0])/a == r)
    loss = {}
    for z, row in joint.items():
        p = sum(row.values())
        require(p > 0)
        loss[z] = dec(p)*kl([w/p for w in row.values()], [F(1, 8)]*8)
    old_lower = dec(F(1, 4)-a)*binary_kl((F(1, 16)-a)/(F(1, 4)-a), F(1, 4))
    tilt = 4*dec(r)
    new_lower = dec(a)*(tilt*dec(r) - ((6+tilt.exp()+(-tilt).exp())/8).ln())/D(2).ln()
    require(sum(loss[c] for c in code) >= old_lower and loss[y] >= new_lower)
    scale = (dec(delta).ln()*4/3).exp()
    unrestricted = binary_kl(e, F(7, 8))
    excess = sum(loss.values())-unrestricted
    require(excess > 0)
    return dict(delta=str(delta), extra_probability=str(a), mean_distance=str(e),
                excess_bits=float(excess),
                lower_over_delta_power=float((old_lower+new_lower-unrestricted)/scale),
                witness_over_delta_power=float(excess/scale))


def report():
    with localcontext() as ctx:
        ctx.prec = 60
        coefficient = 3*(D(6).ln()/3).exp()/D(2).ln()
        rows = [check(k) for k in (3, 4, 5, 6, 8, 10, 12, 16, 20)]
        for field in ("lower_over_delta_power", "witness_over_delta_power"):
            require(abs(rows[-1][field]-float(coefficient)) < 1e-8)
        return dict(b=7, layouts=17, exponent="4/3", limiting_coefficient=float(coefficient),
                    scope="Uniform inputs, hidden distance, radius one. Finite lower and upper "
                          "values use a Hamming code plus one word at the stated extra probability. "
                          "Excess is relative to the "
                          "unrestricted optimum at the same mean budget.",
                    arithmetic="Rational joint law, 60-digit decimal logs, final float output.",
                    cases=rows)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
