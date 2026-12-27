"""Exact rational certificates for the five-cycle phase-amplitude estimate."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import factorial, isqrt

PI_LOWER = Fraction(3141592653589793, 10**15)
PI_UPPER = Fraction(3141592653589794, 10**15)
SQRT5_LOWER = Fraction(2236067977499789, 10**15)
SQRT5_UPPER = Fraction(2236067977499790, 10**15)
SINE_SQUARED_LOWER = (3 - SQRT5_UPPER) / 8
SINE_SQUARED_UPPER = (3 - SQRT5_LOWER) / 8
CYCLE = 5
RADICAL_SCALE = 10**10


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def arctangent_enclosure(z, terms):
    partial = sum(((-1)**j * z**(2*j+1) / (2*j+1)
                   for j in range(terms)), Fraction(0))
    adjacent = partial + (-1)**terms * z**(2*terms+1) / (2*terms+1)
    return min(partial, adjacent), max(partial, adjacent)


def constants():
    # Machin's identity and the alternating arctangent series.
    f_low, f_high = arctangent_enclosure(Fraction(1, 5), 16)
    s_low, s_high = arctangent_enclosure(Fraction(1, 239), 16)
    require(PI_LOWER < 16*f_low - 4*s_high, "Invalid lower pi endpoint")
    require(PI_UPPER > 16*f_high - 4*s_low, "Invalid upper pi endpoint")
    require(SQRT5_LOWER**2 < 5 < SQRT5_UPPER**2, "Invalid sqrt(5) endpoints")


def sqrt_lower(value):
    scaled = value * RADICAL_SCALE**2
    return Fraction(isqrt(scaled.numerator // scaled.denominator), RADICAL_SCALE)


def sine_lower(angle):
    # At all arguments used below the terms decrease and the truncation
    # ends with a negative term.
    return sum(((-1)**j * angle**(2*j+1) / factorial(2*j+1)
                for j in range(6)), Fraction(0))


def cosine_lower(angle):
    return sum(((-1)**j * angle**(2*j) / factorial(2*j)
                for j in range(6)), Fraction(0))


def profile_ratio_upper(amplitude, mass_lower):
    b = (amplitude**2 + 8*amplitude*(1+amplitude)
         + Fraction(8, 3)*(1+amplitude)**2)
    return 4/PI_LOWER**2 + b/(2*CYCLE*(CYCLE+mass_lower))


def phase_left_lower(angle):
    sine = sine_lower(angle)
    sine_twice = sine_lower(2*angle)
    require(sine >= 0 and sine_twice >= 0, "Negative sine enclosure")
    return 2*sine**2 + sine_twice*(PI_LOWER/2-angle)


def verify_angle(amplitude, mass_lower, angle):
    target = 2*CYCLE**2*SINE_SQUARED_UPPER*(1+amplitude)/mass_lower
    require(phase_left_lower(angle) >= target, "Invalid angle upper bound")


def verify_local(upper):
    mass = sqrt_lower(CYCLE**2-upper**2)
    ratio = profile_ratio_upper(upper, mass)
    angle = Fraction(169, 400)
    verify_angle(upper, mass, angle)
    require(2*angle < PI_LOWER/2, "Nonpositive phase curvature")
    curvature = (1-upper)*cosine_lower(2*angle)
    variance = (sqrt_lower(ratio) + Fraction(1, RADICAL_SCALE)
                + upper/((CYCLE+mass)*SQRT5_LOWER))
    margin = ((1-Fraction(1, CYCLE**2))*curvature
              - (1-SINE_SQUARED_LOWER)*variance**2)
    require(margin > Fraction(1, 50), "Local estimate failed")


def verify_harmonic(lower, upper, angle):
    mass = sqrt_lower(CYCLE**2-upper**2)
    ratio = profile_ratio_upper(upper, mass)
    verify_angle(upper, mass, angle)
    harmonic = ((mass/CYCLE)*(PI_LOWER/(2*CYCLE))**2/SINE_SQUARED_UPPER
                * (sine_lower(angle)/angle)**2)
    require(ratio < 1, "Harmonic profile bound must be below one")
    ceiling = 1-(1-ratio)*lower**2
    require(harmonic-ceiling > Fraction(1, 1000), "Harmonic estimate failed")


if __name__ == "__main__":
    constants()
    require(2*CYCLE**2*SINE_SQUARED_UPPER < sqrt_lower(Fraction(CYCLE**2-1)),
            "Concentrated phase not excluded")
    verify_local(Fraction(1, 4))
    right_bound_and_angle = (
        (27, 4311), (31, 4487), (38, 4808), (49, 5357), (64, 6230),
        (80, 7441), (91, 8643), (97, 9630), (99, 10083), (100, 10353),
    )
    left = 25
    for right, angle in right_bound_and_angle:
        verify_harmonic(Fraction(left, 100), Fraction(right, 100),
                        Fraction(angle, 10000))
        left = right
    require(left == 100, "Amplitude interval incomplete")
    print("Five-cycle certificate passed: one local region and ten harmonic intervals.")
