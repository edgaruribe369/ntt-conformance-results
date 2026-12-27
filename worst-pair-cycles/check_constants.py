"""Check rational bounds used in the odd-cycle worst-pair proof."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import factorial


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def angle_bounds(z, odd):
    terms = [(-1)**j * z**(2*j+odd) / factorial(2*j+odd) for j in range(6)]
    lower = sum(terms)
    next_term = z**(12+odd) / factorial(12+odd)
    require(z >= 0 and z*z <= (3+odd)*(4+odd), "Use the decreasing tail")
    return lower, lower + next_term


def arctan_bounds(z):
    lower = sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(8))
    return lower, lower + z**17/17


def check():
    a_lo, a_hi = arctan_bounds(F(1, 5))
    b_lo, b_hi = arctan_bounds(F(1, 239))
    pi_lo, pi_hi = F("3.14"), F("3.142")
    require(pi_lo < 16*a_lo - 4*b_hi <= 16*a_hi - 4*b_lo < pi_hi,
            "Pi enclosure by Machin's identity")

    h_max = pi_hi / 10
    cos_h = angle_bounds(h_max, 0)[0]
    limit_linear = pi_hi**2/8*(1 + h_max**2/(6*cos_h**4))
    require(limit_linear < F("1.26"), "Linear log-loss bound")
    limit_cubic = F("1.26")**3/(12*(1-F(".126")**2))
    require(limit_cubic < F(".17"), "Cubic excess")
    require(F("1.26") + F(".17")/25 < F("1.267"), "Total log loss")

    for angle, n in ((F(".8"), 5), (F(".74"), 7)):
        require(angle_bounds(angle, 1)[0]**2 > F("2.534")/n,
                "Initial maximum angle")
    sum_of_sines = (angle_bounds(F(".74"), 1)[0]**2
                    + (F(1, 2)-F(".8")/pi_lo)**2)
    require(sum_of_sines > F("2.534")/5, "Five-angle maximum bound")
    require(angle_bounds(F("1.48"), 0)[0] > F(".09"),
            "Initial local log-loss curvature")
    require(F(".17")*2/F(".09") < F("1.945")**2, "Angle radius")
    sqrt5_lower = F("2.236")
    require(sqrt5_lower**2 < 5, "Square root lower bound")
    require(h_max + F("1.945")/(5*sqrt5_lower) < F(".49"),
            "Sharper maximum angle")
    require(angle_bounds(F(".98"), 0)[0] > F(".55"), "Sharper curvature")
    require(1-h_max*h_max/6 > F(".98"), "Sinc denominator")
    require(angle_bounds(F(".49"), 0)[0] > F(".88"), "Cosine denominator")
    ratio = (1 + F("1.945")/(F("1.57")*sqrt5_lower))/(F(".98")*F(".88"))
    require(ratio < F("1.82"), "Lipschitz bound")
    require((1-F(".126")**2)/2 > F(".49"), "Hyperbolic slope bound")
    require(F(".49")*F(".55")/2 > F("1.267")*F("1.82")**2/40,
            "Positive net curvature")


if __name__ == "__main__":
    check()
    print("All uniform-winding proof constants verified by exact rational arithmetic.")
