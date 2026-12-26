"""Check the uniform lower construction, with an algebraic test of the constants."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from math import sqrt, pi
import numpy as np
from axial import cost, rows, probe, outputs

if not __debug__:
    raise RuntimeError("Enable assertions.")

# Positive quadratic remainder in the lower bound and discrete projection estimate.
assert F(29,360) - F(8,45)**2/(4*F(1,3)) > 0
k = F(14,11) - F(44,7*96*96)
assert k*k*(k*k-1)>1
assert 4/96/np.tan(pi/96)>float(k)
points = 0
for j in range(1, 257):
    c = j/256
    s = c/(1+2*c)
    p = np.array([1-2*s,s,s])
    H = lambda u: sqrt((1-c*c)*(s+u)**2+c*c*(1-s)**2)
    assert 1-2*s >= s*(1-s)**2/H(0)
    state = outputs(probe(c), rows(s))
    match = cost(p,p,state)
    for eps in [0,s*s/128,s*s/3,s*s,c*c,1]:
        e = min(s*s,eps)
        q = p + np.array([0,-e,e])
        value = cost(p,q,state)
        gain = s*(e/s+H(0)-H(e/s))/2
        assert abs(match-value-gain)<1e-12
        assert min(c*c,eps)/24-1e-12 <= gain <= min(c*c,eps/2)+1e-12
        points += 1
print(points, "matrix comparisons for the uniform lower construction passed")
print("Rational tilt and lower-bound constants passed")


# Certify the ordering for the noisy-reference example using only rational
# operations. For B, 8 times the error is a maximum of nonnegative terms.
v, c = F(9, 10), F(3, 4)
t02 = 1 - c*c
Alo, Ahi = F(2503468, 10**7), F(2503469, 10**7)
S2 = 1 + (4*v*v - 1)*c*c
assert (Alo*48/5 - v)**2 < S2 == F(113,50)
assert (Ahi*48/5 - v)**2 > S2
assert F(1,4) < Alo and v*v > t02
# The other r=0 candidate has upper bound 4/sqrt(3) < 12/5.
assert F(16,3) < F(12,5)**2
for r, target, lo, hi in [
    (F(3,5), F(8748,2171), F(25091,10**5), F(25093,10**5)),
    (F(16,25), F(47385,11816), F(2503198,10**7), F(2503199,10**7)),
]:
    a, b = 1+v*r, 1-v*r
    P = 4*v*v-a*a
    ts2 = 4*v*v*b*b/(P*(P+b*b))
    assert P > 0 and t02 < ts2 < 1
    L02 = 4*v*v-P*t02
    assert L02 < (2-abs(r-v))**2  # constant odd block at the cap
    assert 4 < 4*v*v*(P+b*b)/P == target
    assert (8*lo)**2 < target < (8*hi)**2
    if r == F(3,5):
        assert 1-ts2 == F(584,2171) and Ahi < lo
        # sqrt(L02)+b*sqrt(t02) < 2, via two squarings
        assert L02*40000 == 114403 and b*b*t02*40000 == 3703
        assert 4-L02-b*b*t02 > 0
        assert (4-L02-b*b*t02)**2 > 4*L02*b*b*t02
    else:
        assert hi < Alo
        assert Alo - hi > F(26,10**6) > F(3,8)*F(4,10**5) + F(1,2)*F(1,10**5) == F(20,10**6)
print("Exact noisy-reference ranking and endpoint comparisons passed")
