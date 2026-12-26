"""Recorded-length calculations. Python 3, NumPy, SciPy. No external data."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import math
from fractions import Fraction as Q
import numpy as np
from scipy.stats import binom


def Phi(x):
    return math.erfc(-x / math.sqrt(2.0)) / 2


def root(f, lo, hi):
    """Increasing function, endpoints protected from roundoff."""
    if f(lo) >= 0:
        return lo
    if f(hi) <= 0:
        return hi
    for _ in range(65):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def gaussian(c, eps):
    """The examples use c=2, away from small-signal cancellation."""
    if c <= 0 or not (0 < eps <= 1):
        raise ValueError("require c>0 and 0<eps<=1")
    A = lambda u: 3*Phi(u/3) - 1 - Phi(u)
    B = lambda v: 2*Phi(c/2) - Phi(c-v) - Phi(v)
    def budget(u, v):
        a, b = math.expm1(4*u*u/9), -math.expm1(c*(v-c/2))
        return 0. if a+b == 0 else a*b/(a+b)
    s = root(lambda z: A(z)-B(z), 0., c/2)
    cap = budget(s, s)
    if eps >= cap:
        u = v = s
    else:
        v_of = lambda u: root(lambda z: A(u)-B(z), s, c/2)
        u = root(lambda x: budget(x,v_of(x))-eps, 0., s)
        v = v_of(u)
    e = min(eps, cap)
    p = e / math.expm1(4*u*u/9)
    alpha = (2*u/(3*c))**2
    gain = A(u) + eps*(Phi(v)-Phi(u))
    # Direct evaluation of both Gaussian positive parts.
    actual = 0.
    for a, prob, delta in [(2*u/3,p,e),(c,1-p,-e)]:
        t = 1 + delta/prob
        z = a/2 + math.log(t)/a
        actual += prob*(2*Phi(a/2)-1 - (Phi(a-z)-t*Phi(-z)))
    assert 0 < p < p+e < 1 and abs(actual-gain) < 2e-12
    assert abs(A(u)-B(v)) < 2e-12
    return u, v, alpha, p, e, cap, gain


def finite(M, c, eps, solution):
    """Lower witness and common interval upper estimate for all count laws.

    Each branch has one binary sign measurement per use. All calculations
    use floating point. These bounds are not interval-certified.
    """
    u,v,alpha,p,e,_,_ = solution
    r = c/math.sqrt(M)
    plus = (1+r)/2
    sizes = np.arange(1, M+1)

    def cost(n,t):
        k = np.floor((math.log(t)-n*math.log1p(-r)) /
                     (math.log1p(r)-math.log1p(-r)))
        y = binom.sf(k,n,.5)
        return binom.sf(k,n,plus)-t*y, y

    base, ystar = cost(sizes,1.)
    m = max(1,round(M*alpha))
    lower = p*(base[m-1]-cost(m,1+e/p)[0]) + (1-p)*(base[M-1]-cost(M,1-e/(1-p))[0])
    low, high = Phi(-v), Phi(-u)
    selected = np.clip(ystar,low,high)
    k = binom.isf(selected,sizes,.5)
    fraction = (selected-binom.sf(k,sizes,.5))/binom.pmf(k,sizes,.5)
    assert fraction.min() > -1e-6 and fraction.max() < 1+1e-6
    power = binom.sf(k,sizes,plus) + np.clip(fraction,0,1)*binom.pmf(k,sizes,plus)
    regret = base - (power-selected)
    upper = np.max(regret) + eps*(high-low)
    assert regret.min() > -1e-8 and lower <= upper + 1e-8
    return m, float(lower), float(upper)


def projective():
    checked = 0
    for M in range(2,13):
        half = Q(1,2)
        cost = lambda q: max(0,half-q/2)+max(0,half-(1-q)/2**M)
        for i in range(65):
            eps = Q(i,64)
            gain = cost(half)-min(cost(Q(j,64)) for j in range(65) if abs(j-32)<=i)
            assert gain == min(half,eps)*(half-Q(1,2**M))
            checked += 1
    return checked


if __name__ == '__main__':
    assert projective() == 715
    print("c,epsilon,M,m_short,short_weight,mass_moved,cap,lower_estimate,upper_estimate,limit")
    c = 2.
    for eps in [.05,.10,1.]:
        sol = gaussian(c,eps)
        u,v,alpha,p,e,cap,gain = sol
        for M in [400,1600,6400,25600,102400]:
            m,lower,upper = finite(M,c,eps,sol)
            print(f"{c:g},{eps:g},{M},{m}," + ",".join(f"{x:.9f}" for x in (p,e,cap,lower,upper,gain)))
        assert max(abs(lower-gain),abs(upper-gain)) < 1e-4
