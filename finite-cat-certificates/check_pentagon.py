"""Integer interval certificate for all pentagon branch weights."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt

# 52 fractional bits are used throughout, with outward arithmetic.
UNIT = 1 << 52
N = 5
SIGNS = tuple(tuple((-1)**((j-i) % N) for j in range(N)) for i in range(N))


def ratio(p, q=1):
    return p * UNIT // q, -(-p * UNIT // q)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def mul(x, y):
    endpoints = [i*j for i in x for j in y]
    return min(endpoints) // UNIT, -(-max(endpoints) // UNIT)


def div(x, y):
    assert y[0] > 0
    return (
        min(i * UNIT // j for i in x for j in y),
        max(-(-i * UNIT // j) for i in x for j in y),
    )


def square(x):
    low = 0 if x[0] <= 0 <= x[1] else min(abs(i) for i in x)
    high = max(abs(i) for i in x)
    return low*low // UNIT, -(-high*high // UNIT)


def sqrt(x):
    assert x[0] >= 0
    return isqrt(x[0] * UNIT), isqrt(x[1] * UNIT) + 1


def linear_vector(signs, values):
    result = (0, 0)
    for sign, value in zip(signs, values):
        result = add(result, value) if sign == 1 else sub(result, value)
    return result


def atan_reciprocal(q):
    # Forty terms end with a negative term.
    lower = sum(
        Fraction((-1)**i, (2*i+1)*q**(2*i+1))
        for i in range(40)
    )
    return lower, lower + Fraction(1, 81*q**81)


def pi_enclosure():
    # Machin's identity follows by the tangent addition formula.
    a, b = atan_reciprocal(5), atan_reciprocal(239)
    lower, upper = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    lower *= UNIT
    upper *= UNIT
    return lower.numerator//lower.denominator, -(-upper.numerator//upper.denominator)


PI = pi_enclosure()
HALF_PI = mul(PI, ratio(1, 2))
TURN = mul(ratio(2, 25), add(ratio(3), sqrt(ratio(5))))
ONE = ratio(1)


def trig(angle, offset):
    """Alternating Taylor enclosure on [0, pi/2], offset 0 or 1."""
    zz = square(angle)
    top = (0, 0)
    for i in reversed(range(14)):
        top = add(mul(top, zz), ratio((-1)**i, factorial(2*i+offset)))
    if offset == 1:
        top = mul(top, angle)
    # Fourteen terms end on a negative term. The remainder is
    # nonnegative and < (8/5)^28 / 28! < 2^-52.
    return top[0], top[1]+1


@lru_cache(maxsize=8192)
def sin_cos(q):
    a = mul(HALF_PI, (q, q))
    return trig(a, 1), trig(a, 0)


def ingredients(lo, hi, parameter):
    s = (sin_cos(lo)[0][0], sin_cos(hi)[0][1])
    c = (sin_cos(hi)[1][0], sin_cos(lo)[1][1])
    s2 = square(s)
    t = mul(parameter, s2)
    inv = sub(ONE, t)
    w = sqrt(inv)
    q1 = mul(HALF_PI, div(mul(s, c), inv))
    q1 = (-q1[1], -q1[0])
    q2a = mul(square(HALF_PI), div(sub(square(s), square(c)), inv))
    q2 = sub(q2a, mul(mul(ratio(2), parameter), square(q1)))
    return w, q1, q2, s2


def fixed_dual(lo, hi, parameter):
    h = ratio(1, N)
    balance, _, _, balance_s2 = ingredients(*h, parameter)
    profile = []
    for l, h in zip(lo, hi):
        weight, q1, q2, s2 = ingredients(l, h, parameter)
        adjust = div(sub(balance_s2, s2), mul(balance, add(weight, balance)))
        profile.append((add(ONE, mul(parameter, adjust)), q1, q2, adjust))
    dual = []
    adjusted = []
    for signs in SIGNS:
        numerator = denominator = ONE
        numerator_adjusted = denominator_adjusted = (0, 0)
        for sign, (w, _, _, wdiff) in zip(signs, profile):
            if sign == 1:
                numerator_adjusted = add(numerator_adjusted, mul(numerator, wdiff))
                numerator = mul(numerator, w)
            else:
                denominator_adjusted = add(denominator_adjusted, mul(denominator, wdiff))
                denominator = mul(denominator, w)
        dual.append(div(numerator, denominator))
        adjusted.append(div(sub(numerator_adjusted, denominator_adjusted), denominator))
    eta = [linear_vector(row, dual) for row in zip(*SIGNS)]
    difference = linear_vector([1]*N, adjusted)
    return difference, dual, eta, [p[1] for p in profile], [p[2] for p in profile]


def hessian_upper(dual, eta, q1, q2, parameter):
    largest_weight = max(d[1] for d in dual)
    largest_gradient = max(square(x)[1] for x in q1)
    leading = mul(mul(ratio(11), parameter), mul((0, largest_weight), (0, largest_gradient)))[1]
    return leading + max(mul(a, b)[1] for a, b in zip(eta, q2))


def closure(lo, hi):
    """Intersect with simplex and the ordering x_0 >= every x_i."""
    if sum(lo) > UNIT or sum(hi) < UNIT:
        return None
    lowest0 = max(lo)
    lo = (lowest0, *lo[1:])
    hi = tuple(min(h, hi[0]) for h in hi)
    if sum(lo) > UNIT or sum(hi) < UNIT or any(l>h for l,h in zip(lo,hi)):
        return None
    ltot, htot = sum(lo), sum(hi)
    lo = tuple(max(l, UNIT-htot+h) for l,h in zip(lo,hi))
    hi = tuple(min(h, UNIT-ltot+l) for l,h in zip(lo,hi))
    return lo, hi


def choose_center(lo, hi):
    result = [(l+h)//2 for l,h in zip(lo,hi)]
    diff = UNIT-sum(result)
    for i in range(N):
        offset = max(lo[i]-result[i], min(diff, hi[i]-result[i]))
        result[i] += offset
        diff -= offset
    assert diff == 0
    return result


def gradient_envelope(lo, hi, center, gradient):
    mid = [(x+y)//2 for x,y in gradient]
    rad = [max(c-l,h-c) for l,h,c in zip(lo,hi,center)]
    diff = UNIT-sum(lo)
    opt = 0
    for i in sorted(range(N), key=mid.__getitem__, reverse=True):
        put = min(hi[i]-lo[i], diff)
        diff -= put
        opt += mid[i] * (lo[i]+put-center[i])
    error = sum(max(g-a,b-g)*r for (a,b),g,r in zip(gradient,mid,rad))
    return -(-(opt+error) // UNIT), sum(r*r for r in rad)


def certify():
    local_lo = ratio(1, 6)[0]
    local_hi = ratio(7, 30)[1]
    # Independently certify local concavity in each parameter slice.
    for i in range(32):
        l = i*TURN[1]//32
        h = -(-(i+1)*TURN[1]//32)
        local = fixed_dual([local_lo]*N, [local_hi]*N, (l,h))
        assert hessian_upper(*local[1:], (l,h)) < 0
    counts = dict(infeasible=0, path=0, local=0, direct=0, taylor=0, split=0)
    stack = [((0,)*N, (UNIT,)*N, (0, TURN[1]))]
    while stack:
        lo, hi, parameter = stack.pop()
        box = closure(lo, hi)
        if box is None:
            counts['infeasible'] += 1
            continue
        lo, hi = box
        if min(lo) >= local_lo and max(hi) <= local_hi:
            counts['local'] += 1
            continue
        # A whole box admits the alternating path dual when the
        # bond at the largest phase is uniformly below the cap.
        weight = ingredients(lo[0], lo[0], parameter)[0]
        if square(weight)[1] <= ratio(2, 3)[0]:
            counts['path'] += 1
            continue
        diff, dual, eta, q1, q2 = fixed_dual(lo, hi, parameter)
        if diff[1] < 0:
            counts['direct'] += 1
            continue
        center = choose_center(lo, hi)
        v, _, z, d, _ = fixed_dual(center, center, parameter)
        grad = [mul(a,b) for a,b in zip(z,d)]
        lin, rad2 = gradient_envelope(lo, hi, center, grad)
        bound = max(0, hessian_upper(dual, eta, q1, q2, parameter))
        remainder = -(-(bound*rad2) // (2*UNIT*UNIT))
        if v[1]+lin+remainder < 0:
            counts['taylor'] += 1
            continue
        i = max(range(N), key=lambda j: hi[j]-lo[j])
        width = parameter[1]-parameter[0]
        if width > (hi[i]-lo[i])*2:
            mid = (parameter[0]+parameter[1])//2
            stack.append((lo, hi, (parameter[0], mid)))
            stack.append((lo, hi, (mid, parameter[1])))
        else:
            assert hi[i]-lo[i] >= 2, 'Could not classify a grid cell'
            mid = (lo[i]+hi[i])//2
            stack.append((lo, (*hi[:i], mid, *hi[i+1:]), parameter))
            stack.append(((*lo[:i], mid, *lo[i+1:]), hi, parameter))
        counts['split'] += 1
    leaves = sum(value for kind, value in counts.items() if kind != 'split')
    if leaves != counts['split'] + 1:
        raise ArithmeticError('A binary partition leaf is missing')
    return counts


if __name__ == '__main__':
    counts = certify()
    for classification, count in counts.items():
        print(f'{classification}: {count}')
    print('Certified the full pentagon critical weight interval.')
