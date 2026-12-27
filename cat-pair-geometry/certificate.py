"""Exact finite certificate for unequal site moduli at n=8 and p=1/10000."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction
from math import factorial


def check(condition):
    if not condition:
        raise ArithmeticError("Rational certificate did not pass")


def atan_series(reciprocal, terms):
    x = Fraction(1, reciprocal)
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))


def pi_bounds():
    # Machin's identity. The alternating series gives the indicated bounds.
    return (16*atan_series(5, 12)-4*atan_series(239, 11),
            16*atan_series(5, 11)-4*atan_series(239, 12))


def series(x, offset, terms):
    return sum((-1)**k * x**(2*k+offset) / factorial(2*k+offset)
               for k in range(terms))


def cot_bounds(m):
    low, high = (angle / (2*m) for angle in pi_bounds())
    # Cotangent decreases. Even term counts give lower bounds.
    return (series(high, 0, 6) / series(high, 1, 7),
            series(low, 0, 7) / series(low, 1, 6))


def main():
    lo7, _ = cot_bounds(7)
    _, hi8 = cot_bounds(8)
    rms = Fraction(9354143, 10**7)
    check(rms*rms < Fraction(7, 8))
    polygon_upper = Fraction(143639, 10**5)
    center_lower = Fraction(7191, 5000)
    check(2*hi8/7 < polygon_upper)
    check(2*rms*(lo7+1)/7 > center_lower)

    # |S-1| <= 2p: S >= q(1-p*kappa^2), and for the upper side
    # the maximum pair squared radius is 16/7 and diameter <= 2 sqrt(8/7).
    p = Fraction(1, 10**4)
    q = 1-p
    kappa = Fraction(719, 1000)
    check(kappa*kappa < 1)
    upper_radius = Fraction(107, 100)
    check(upper_radius**2 > Fraction(8, 7))
    check(p*kappa*kappa*Fraction(8, 7)+2*kappa*upper_radius < 2)
    check(kappa*(1+kappa*kappa)*Fraction(3, 2) < 2)
    check(2*upper_radius < 3)
    # R of the witness < 3/2 from the exact distance formula.
    _, hi7 = cot_bounds(7)
    rms_upper = Fraction(935415, 10**6)
    check(rms_upper*rms_upper > Fraction(7, 8))
    check(2*rms_upper*(hi7+1)/7 < Fraction(3, 2))

    # Normalize by the product amplitude L=sqrt(2/n)=1/2.
    uniform_bound = 1 + (-p+p*q*polygon_upper**2/(4*(q-p)))/2
    witness_bound = 1+p*(-1-kappa*kappa+kappa*center_lower)/2-2*p*p
    check(witness_bound > uniform_bound)
    print("Certified 7+center witness beats every uniform-modulus signal")
    print(f"n=8 p=0.0001 normalized gap exceeds {float(witness_bound-uniform_bound):.11g}")


if __name__ == "__main__":
    main()
