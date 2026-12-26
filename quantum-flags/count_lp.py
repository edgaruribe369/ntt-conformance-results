"""Independent primal LP check of the recorded three/four-use comparison.

Run with Python 3, NumPy and SciPy. No input files, sorting, hinge formulas or
network access. The expected values below are rounded comparison targets from
the separate algebraic calculation. The LP is floating point, not a certificate.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import math
from itertools import product
import numpy as np
from scipy.optimize import brentq, linprog
from scipy.sparse import coo_matrix

TOL = 1e-10


def solver(weight, a, b):
    """One variable per simulated label word and one per positive excess."""
    lengths, words, mass = [], [], []
    for n in (3, 4):
        for labels in product((0, 1), repeat=n):
            lengths.append(n)
            for signs in product((-1, 1), repeat=n):
                mass.append(math.prod((weight, 1-weight)[j]*(1+y*(a, b)[j])
                                      for j, y in zip(labels, signs))/2**n)
                words.append((n, len(lengths)-1))
    rows, labels = len(mass), len(lengths)
    assert (labels, rows) == (24, 320)
    # Positive excess >= true mass - simulated label-word mass / 2**n.
    # The final inequalities encode |simulated P(N=3) - p| <= eps.
    mask = (np.array(lengths) == 3).astype(int)
    A = np.zeros((rows+2, rows+labels))
    A[rows, :labels] = mask
    A[rows+1, :labels] = -mask
    for r, (n, k) in enumerate(words):
        A[r, k] = -1/2**n
        A[r, r+labels] = -1
    A = coo_matrix(A)
    norm = np.r_[np.ones(labels), np.zeros(rows)][None, :]

    def value(p, eps):
        law = np.array([p if n == 3 else 1-p for n, _ in words])
        rhs = np.r_[-law*mass, p+eps, eps-p]
        result = linprog(1-norm[0], A_ub=A, b_ub=rhs, A_eq=norm, b_eq=[1.],
                         bounds=(0, None), method='highs',
                         options={'dual_feasibility_tolerance': TOL,
                                  'primal_feasibility_tolerance': TOL})
        if not result.success:
            raise ArithmeticError(result.message)
        return result.fun
    return value


def main():
    A = solver(.5, 4/15, 12/15)
    B = solver(.8, 4*math.sqrt(3)/15, 4*math.sqrt(13)/15)
    gap = lambda p, eps: A(p, eps)-B(p, eps)
    results = []

    def compare(name, got, expected):
        if not abs(got-expected) <= TOL:
            raise ArithmeticError((name, got, expected))
        results.append(name)
        print(f"{name} {got:.11f}")

    for label, value, matched, free in [
        ('A', A, .461213580246913, .459583950617284),
        ('B', B, .463508753375659, .457473770287982),
    ]:
        compare(label+' matched at p=0.5', value(.5, 0), matched)
        compare(label+' unrestricted at p=0.5', value(.5, 1), free)
    for p, expected in [(.4, .000049078988993), (.7, -.000060066253112),
                        (.83, .000123020191358)]:
        compare(f'gap at p={p} eps=0.063', gap(p, .063), expected)
    for i, (lo, hi, expected) in enumerate([
        (0, .4, .319737440290619), (.4, .7, .534900032414804),
        (.7, .83, .814362595561407), (.83, 1, .843773098446989)
    ], start=1):
        root = brentq(lambda p: gap(p, .063), lo, hi, xtol=1e-14)
        compare(f'root {i} at eps=0.063', root, expected)
    root = brentq(lambda eps: gap(.5, eps), .02, .09, xtol=1e-14)
    compare('budget crossing at p=0.5', root, .062796844134005)
    compare('gap at predicted peak', gap(.662781163321471, 1), .004015720832973)
    if len(results) != 13:
        raise ArithmeticError("unexpected comparison count")
    print(f"{len(results)} comparisons passed at absolute tolerance {TOL:g}")


if __name__ == '__main__':
    main()
