# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check cubic phase constructions and the finite fair-score certificate."""

import cmath
from fractions import Fraction
from math import cos, pi, sin, sqrt
import unittest

from all_mask_certificate import all_mask_certificate


def signed_residues(modulus, base):
    return [value % modulus for value in base]


def lifts(p, representatives):
    return [value + p**2 * high for value in representatives for high in range(p)]


def direct_cycle_ratios(p, slope, x_labels, y_labels, z_labels):
    dimension = p**3
    inverse = pow(4 * slope, -1, dimension)
    roots = [cmath.exp(2j * pi * value / dimension) for value in range(dimension)]
    gauss = sum(roots[(slope * u * u) % dimension] for u in range(dimension))
    gauss /= sqrt(dimension)
    for x in x_labels:
        for z in z_labels:
            yield gauss * sum(
                roots[(-inverse * (y - z - 2 * slope * x)**2) % dimension]
                for y in y_labels
            ) / p


class CubicChecks(unittest.TestCase):
    def test_all_masks_and_rigorous_score_gap(self):
        count, lower_grid = all_mask_certificate()
        self.assertEqual(count, 1562275)
        self.assertGreaterEqual(lower_grid, 4641003)
        epsilon = Fraction(73, 10**8)
        z_upper = 81 * Fraction(1733, 1000) * epsilon
        self.assertLess(z_upper, Fraction(103, 10**6))
        root_upper = Fraction(1015, 10**5)
        self.assertLess(z_upper, root_upper**2)
        distance = 8 * root_upper + 640 * z_upper
        self.assertLess(3 * distance + distance**2, Fraction(lower_grid, 10**7))

    def test_scalar_phase_attainment_across_odd_primes(self):
        for p, slope in ((3, 1), (3, 2), (5, 2), (7, 3)):
            square = pow(slope, (p - 1)//2, p) == 1
            gamma = (1 if square else -1) * (1 if p % 4 == 1 else 1j)
            inv = pow(4 * slope, -1, p)
            phases = {r: gamma * cmath.exp(2j*pi*((-inv*r*r) % p)/p)
                      for r in range(p)}
            best = min(phases, key=lambda r: abs(phases[r]-1))
            self.assertNotEqual(best, 0)
            mu = (2 * best) % p
            digit = range(p)
            h = (p + 1)//2
            x = signed_residues(p*p, [pow(2*slope, -1, p*p)*mu*u for u in digit])
            y = signed_residues(p*p, [mu*(u+h*p) for u in digit])
            z = signed_residues(p*p, [mu*u for u in digit])
            ratios = direct_cycle_ratios(p, slope, lifts(p,x), lifts(p,y), lifts(p,z))
            self.assertLess(max(abs(eta-phases[best]) for eta in ratios), 2e-12)

    def test_centered_intervals_saturate_carry_distance(self):
        for p, slope in ((5, 1), (13, 4)):
            root = next(t for t in range(1,p) if (t*t-slope) % p == 0)
            mu = 2 * root
            center = (p-1)//2
            z = signed_residues(p*p, [mu*u for u in range(-center,center+1)])
            x = signed_residues(p*p, [pow(2*slope,-1,p*p)*value for value in z])
            if p == 5:
                ratios = list(direct_cycle_ratios(p,slope,lifts(p,x),lifts(p,z),lifts(p,z)))
                mean_squared = sum(abs(eta-1)**2 for eta in ratios) / len(ratios)
            else:
                y_by_residue = {value % p: value for value in z}
                inv = pow(4*slope, -1, p)
                ratios = (cmath.exp(2j*pi*((-inv*((y_by_residue[t % p]-t)//p)**2) % p)/p)
                          for xx in x for zz in z for t in (2*slope*xx+zz,))
                mean_squared = sum(abs(eta-1)**2 for eta in ratios) / p**2
            self.assertAlmostEqual(sqrt(mean_squared), sqrt(1-1/p**2)*sin(pi/p), places=11)

    def test_dimension_27_explicit_label_score(self):
        p = 3
        x = lifts(p, [0, 1, 5])
        y = lifts(p, [6, 7, 8])
        z = lifts(p, [0, 1, 2])
        self.assertLess(max(abs(eta-cmath.exp(-1j*pi/6)) for eta in
                            direct_cycle_ratios(p, 1, x, y, z)), 2e-12)
        score = (1 + 2*cos(pi/18)/sqrt(3))/3
        self.assertAlmostEqual(score, 0.7123860142010859, places=14)
        self.assertGreater((1+2/sqrt(3))/3-score, 0.00584)


if __name__ == "__main__":
    unittest.main()
