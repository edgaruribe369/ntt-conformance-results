# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Independently expand the balanced-ring coherence in total degree."""
from math import comb
import sympy as sp

c, s, x, y, t = sp.symbols("c s x y t")
l = 1-c


def clean(expr):
    return sp.factor(sp.rem(sp.expand(expr), s*s-(1-c*c), s))


def truncate(expr, order=4):
    p = sp.Poly(expr, t)
    return sum(coef*t**i for (i,), coef in p.terms() if i <= order)


def root(expr, base):
    square_difference = truncate(expr/base**2-1)
    pows = [sp.Integer(1)]
    for _ in range(4):
        pows.append(truncate(pows[-1]*square_difference))
    return truncate(base*sum(sp.binomial(sp.Rational(1,2), i)*p
                             for i,p in enumerate(pows)))


m = 1+s*x*t
d = c*y*t
g = c*(1 - (l*x*t)**2/2+(l*x*t)**4/24) + s*(l*x*t-(l*x*t)**3/6)
chord = root(truncate(m*m*g*g+d*d*(1-g*g)), c)
outer = root(truncate((m+chord)/(1+c)), sp.Integer(1))
p2 = clean(sp.expand(outer).coeff(t, 2))
p4 = clean(sp.expand(outer).coeff(t, 4))
print("degree two:", p2)
print("degree four:", sp.Poly(p4, x, y))
coeff2 = sp.Poly(p2, x, y)
assert sp.simplify(coeff2.coeff_monomial(x*x)+coeff2.coeff_monomial(y*y)) == 0
coeff4 = sp.Poly(p4, x, y)
fourth_mean = sp.factor((3*coeff4.coeff_monomial(x**4)
                         +coeff4.coeff_monomial(x*x*y*y)
                         +3*coeff4.coeff_monomial(y**4))/8)
expected = (c-1)**2*(c**3+2*c*c+2*c+2)/(64*c)
print("mean quartic:", fourth_mean)
assert sp.simplify(expected-fourth_mean) == 0
