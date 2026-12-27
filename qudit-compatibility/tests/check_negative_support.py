"""Exhaustively check the negative-coherence spectral support reduction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import ceil

from fractions import Fraction

import numpy as np

from check_qudit_frontier import compositions


def support(counts, beta):
    values = np.asarray(counts, dtype=float)
    roots = np.sqrt(values)
    matrix = beta*np.diag(values)-np.outer(roots,roots)
    return np.linalg.eigvalsh(matrix)[-1]


def predict(dimension, count, beta):
    total = count+1
    threshold = 2*(total-dimension)/(total-2)
    if beta <= 0.:
        return 0.
    if beta < threshold:
        dominant = (total//2, ceil(total/2))
    else:
        dominant = (1, count)
    return support(dominant+(1,)*(dimension-2),beta)


def main():
    betas = (-3.,0.,.001,.1,.5,1.,1.1,1.5,1.75,2.,2.5,5.,40.)
    trials, error = 0, 0.
    for dimension in range(2,9):
        for count in range(2,20):
            total = dimension+count-1
            limits = tuple(compositions(total,dimension))
            cusp = 2*(count+1-dimension)/(count-1)
            for beta in betas+(cusp,):
                actual = max(0., *(support(weights,beta) for weights in limits))
                expected = predict(dimension,count,beta)
                error = max(error,abs(actual-expected))
                assert abs(actual-expected) < 2e-10,(dimension,count,beta,actual,expected)
                trials+=1
    print(f"{trials} negative support cases checked; largest discrepancy {error:.2g}")
    upper = predict(3, 2, 3.)
    assert abs(upper-5) < 1e-12
    assert Fraction(-2, 5) < Fraction(-7, 20)
    # Check the line's exact attainability at 74 and its exclusion at 75.
    count = 74
    center = Fraction(count+1, 2)
    balanced = (38, 37, 1)
    masses = [x/(x-center)**2 for x in balanced]
    low = sum(x*w for x,w in zip(balanced,masses))/sum(masses)
    high = Fraction(count**2+2,count+2)
    assert low <= Fraction(3*count,4) <= high
    for count in (74,75):
        assert (count**2-76*count+100 <= 0) == (count == 74)
    print("Signed qutrit exclusions and depth-74 attainment passed")


if __name__ == "__main__":
    main()
