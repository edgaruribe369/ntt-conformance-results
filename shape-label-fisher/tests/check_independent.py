"""Check finite shape-label examples by exact word enumeration and quadrature."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, pi, sqrt

from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def shape(word, dimension):
    rows = []
    for symbol in word:
        for row in rows:
            position = bisect_right(row, symbol)
            if position == len(row):
                row.append(symbol)
                break
            row[position], symbol = symbol, row[position]
        else:
            rows.append([symbol])
    return tuple([len(row) for row in rows] + [0] * (dimension - len(rows)))


def fisher_from_groups(groups, law, dimension, copies):
    retained = Fraction(0)
    for group in groups:
        mass = sum(law[part] for part in group)
        if mass:
            first_moment = [sum(law[part] * part[i] for part in group) for i in range(dimension)]
            retained += sum(value**2 for value in first_moment) / mass
    return dimension * retained - copies**2


def exact(dimension, copies, labels):
    counts = Counter(shape(word, dimension) for word in product(range(dimension), repeat=copies))
    law = {part: Fraction(count, dimension**copies) for part, count in counts.items()}
    parts = list(law)
    best = Fraction(-1)
    for assignment_tail in product(range(labels), repeat=len(parts) - 1):
        assignment = (0,) + assignment_tail
        groups = [[part for part, value in zip(parts, assignment) if value == group]
                  for group in range(labels)]
        best = max(best, fisher_from_groups(groups, law, dimension, copies))
    return best


def maxwell_density(radius):
    return sqrt(2 / pi) * radius**2 * exp(-radius**2 / 2)


def quadrature_objective(cutoff):
    lower_mass = quad(maxwell_density, 0, cutoff, epsabs=2e-13)[0]
    upper_mass = 1 - lower_mass
    lower_mean = quad(lambda r: r * maxwell_density(r), 0, cutoff, epsabs=2e-13)[0] / lower_mass
    upper_mean = quad(lambda r: r * maxwell_density(r), cutoff, 15, epsabs=2e-13)[0] / upper_mass
    return lower_mass * lower_mean**2 + upper_mass * upper_mean**2


def main():
    for dimension in range(2, 12):
        full = 3 * (dimension - 1)
        penalty = Fraction(dimension**2 - 1, 2 * dimension)
        assert exact(dimension, 2, 2) == full
        assert exact(dimension, 2, 1) == full - penalty
    qutrit = [exact(3, 4, labels) for labels in range(1, 5)]
    assert qutrit == [Fraction(3038, 243), Fraction(1379, 99), Fraction(928, 63), Fraction(136, 9)]
    fitted = minimize_scalar(lambda cutoff: -quadrature_objective(cutoff), bounds=(.1, 5), method="bounded",
                             options={"xatol": 5e-12})
    assert fitted.success
    assert abs(fitted.x - 1.690807013869) < 1e-6
    assert abs(-fitted.fun / 3 - .947364995442) < 2e-12
    exact_mean = quad(lambda r: r * maxwell_density(r), 0, 15, epsabs=2e-13)[0]
    assert abs(exact_mean**2 / 3 - 8 / (3*pi)) < 1e-12
    print(f"Exact word checks d=2..11 for n=2; qutrit labels give {', '.join(map(str, qutrit))}.")
    print(f"Quadrature Maxwell threshold {fitted.x:.8f}, no-label and one-bit fractions "
          f"{exact_mean**2/3:.8f}, {-fitted.fun/3:.8f}.")


if __name__ == "__main__":
    main()
