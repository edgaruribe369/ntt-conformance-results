# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Exact rotation identities and Haar-average constants for boundary weights."""

from fractions import Fraction
from unittest import TestCase


def rotation(quaternion):
    """Return columns of the normalized rational quaternion rotation."""
    w, x, y, z = quaternion
    norm = w*w + x*x + y*y + z*z
    return tuple(tuple(Fraction(v, norm) for v in column) for column in (
        (w*w+x*x-y*y-z*z, 2*(x*y+w*z), 2*(x*z-w*y)),
        (2*(x*y-w*z), w*w-x*x+y*y-z*z, 2*(y*z+w*x)),
        (2*(x*z+w*y), 2*(y*z-w*x), w*w-x*x-y*y+z*z),
    ))


def dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def cross(left, right):
    return tuple(
        left[(i+1) % 3]*right[(i+2) % 3] - left[(i+2) % 3]*right[(i+1) % 3]
        for i in range(3)
    )


def projected_vectors(left_frame, right_frame):
    l, m, a = left_frame
    r, s, b = right_frame
    axial = tuple(x*y for x, y in zip(a, b))
    # Rescale planar vectors by sqrt(2) to keep all entries rational.
    planar = tuple(x*z+y*t for x, y, z, t in zip(l, m, r, s))
    rotated = tuple(x*t-y*z for x, y, z, t in zip(l, m, r, s))
    return axial, planar, rotated


class RankThresholdTests(TestCase):
    def test_diagonal_projector_identities_on_rational_rotations(self):
        marks = (
            (1, 2, 3, 4), (2, 0, 1, -2), (0, -2, 3, 1),
            (2, 1, 0, -3), (1, 0, 0, 0), (1, 1, 1, 0),
        )
        for left in marks:
            for right in marks:
                first, second = rotation(left), rotation(right)
                a, b = first[2], second[2]
                point, v, vprime = projected_vectors(first, second)
                det = dot(point, cross(v, vprime))/2
                expected_det = (b[0]*b[1]*b[2] - a[0]*a[1]*a[2])/2
                self.assertEqual(det, expected_det)
                p, q = cross(point, v), cross(point, vprime)
                trace = (dot(p, p) + dot(q, q))/2
                product = point[0]*point[1]*point[2]
                square = dot(point, point)
                expected_trace = sum(w*w*(x*x+y*y)/2
                                     for w, x, y in zip(point, a, b)) - 3*product
                self.assertEqual(trace, expected_trace)
                self.assertEqual((dot(p, p)*dot(q, q)-dot(p, q)**2)/4, square*det**2)
                bound = sum(w*w*(abs(x)-abs(y))**2/2
                            for w, x, y in zip(point, a, b))
                magnitudes = tuple(map(abs, point))
                dispersion = sum((magnitudes[i]-magnitudes[j])**2
                                 for i in range(3) for j in range(i+1, 3))
                bound += sum(magnitudes)*dispersion/2
                self.assertEqual(trace-bound, 3*(abs(product)-product))

    def test_haar_rank_three_beta_expectations(self):
        # B(a,3)=2/[a(a+1)(a+2)].
        def beta(a):
            return 2/(a*(a+1)*(a+2))

        half = Fraction(1, 2)
        e_inv_a = beta(Fraction(1))/beta(3*half)
        e_inv_b = beta(half)/beta(Fraction(1))
        e_sqrt_a = beta(Fraction(2))/beta(3*half)
        self.assertEqual(e_inv_a*e_inv_b, 7)
        self.assertEqual(e_sqrt_a*e_inv_b, Fraction(7, 4))

    def test_rank_two_ensemble_log_constant(self):
        # A ~ Beta(1,7/2), B ~ Beta(1/2,7/2).
        # Values with their common pi factor removed.
        a_sqrt = Fraction(35, 256)
        b_beta = Fraction(5, 16)
        self.assertEqual(a_sqrt/b_beta, Fraction(7, 16))
        self.assertEqual(Fraction(9, 8)*Fraction(2, 9), Fraction(1, 4))


if __name__ == "__main__":
    import unittest
    unittest.main()
