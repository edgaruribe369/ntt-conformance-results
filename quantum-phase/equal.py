"""Exact coefficients of the Fourier comparison minors over Q(sqrt(5))."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from sympy import Poly, symbols

x, y, h = symbols("x y h")
X, Y, H = (Poly(s, x, y, h, domain='ZZ') for s in (x, y, h))
D, L = 1 + X, 1 + Y


def minus(j):
    return D**j - X**j


def plus(j):
    return D**j + X**j


# Substitute c = x/(1+x), f = y/(1+y), using G as common denominator.
G = 8*D**2*L*plus(2)*minus(6)*minus(10)
P = 8*D**2*L*minus(2)*minus(3)**2*minus(10)
Q = 8*D**2*L*minus(2)*plus(3)**2*minus(10)
R = 8*D**2*L*minus(2)*minus(6)*minus(10)
M = X**2*plus(2)*minus(6)*minus(3)*(minus(2)*minus(5)+Y*plus(2)*plus(5))
N = 2*X**2*L*plus(2)*minus(6)*minus(10) - M
Z = 4*D**4*plus(2)**2*minus(6)**3*minus(10)*X**4*Y

# G times the diagonal entries. Here h is the cosine.
a, b = G-H*P-M, G-H*Q-N
g, e = G+H*G+M, G+H*G+N
j = 1-H**2
minor = b*g-P*G*j
third = minor*a-Z*g
fourth = (a*e-Q*G*j)*minor-Z*(a*b+g*e+2*j*R*G)+Z**2


def certify(poly):
    # For each x^i y^j coefficient, test at h=1 and both other cosines.
    coeff = {}
    for (i, j, k), value in poly.terms():
        coeff.setdefault((i, j), [0]*5)[k] = int(value)
    positive = [False, False]
    for values in coeff.values():
        if sum(values) < 0:
            raise ArithmeticError("Negative coefficient at h=1")
        # 4^4 times this polynomial evaluated at (-1+sqrt(5))/4.
        A, B = 0, 0
        for k in range(4, -1, -1):
            A, B = -A+5*B+4**(4-k)*values[k], A-B
        positive[0] |= sum(values) > 0
        positive[1] |= A > 0 and A*A > 5*B*B
        if A < 0 or A*A < 5*B*B:
            raise ArithmeticError("Negative coefficient at a conjugate cosine")
    if not all(positive):
        raise ArithmeticError("Missing strictly positive coefficient")
    return len(coeff)


if __name__ == "__main__":
    for i, poly in enumerate((b, minor, third, fourth), 1):
        print("Minor", i, "passed", certify(poly), "coefficient groups at three cosines")
