"""Exact finite-dimensional expected total spacing for standard GUE.

Print E[sum_(i<j)|lambda_i-lambda_j|] * sqrt(pi). Uses an
orthogonal-polynomial two-point density and Gaussian moments.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import factorial
import sympy as sp


def coefficient(dimension):
    x, y, s, t = sp.symbols("x y s t", real=True)
    hx = [sp.hermite_prob(i, x) for i in range(dimension)]
    hy = [p.subs(x, y) for p in hx]
    density = 0
    for i in range(dimension):
        for j in range(i + 1, dimension):
            density += (hx[i] * hy[j] - hx[j] * hy[i])**2 / (factorial(i) * factorial(j))
    rotated = sp.Poly(density.subs({x:(s+t)/sp.sqrt(2),y:(s-t)/sp.sqrt(2)}, simultaneous=True), s, t)
    return sum(k*sp.factorial2(a-1)*2**(b//2)*factorial(b//2)
               for (a,b), k in rotated.terms() if a%2 == b%2 == 0)


if __name__ == "__main__":
    for dimension in range(2, 8):
        print(dimension, coefficient(dimension))
