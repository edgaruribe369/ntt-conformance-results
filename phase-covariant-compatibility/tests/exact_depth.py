"""Exact membership and extension depth for rational return rates."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from fractions import Fraction
from math import ceil, floor


def interpolation(x, lo, hi, function):
    return ((hi-x)*function(lo)+(x-lo)*function(hi))/(hi-lo)


def parameters(p0, p1, coherence_squared):
    p0, p1, coherence_squared = map(Fraction, (p0, p1, coherence_squared))
    if not (0 <= p0 <= 1 and 0 <= p1 <= 1 and 0 <= coherence_squared <= p0*p1):
        raise ValueError("Return rates and coherence must define a positive Choi matrix")
    return p0, p1, coherence_squared


def is_compatible(count, p0, p1, coherence_squared):
    """Test membership by rational arithmetic, including threshold equality."""
    p0, p1, coherence_squared = parameters(p0, p1, coherence_squared)
    if count < 1 or not isinstance(count, int):
        raise ValueError("Receiver count must be a positive integer")
    if count == 1 or coherence_squared == 0:
        return True
    limit = count+1
    x, y = limit-count*p0, count*p1
    if x >= count:
        return True
    low = floor(x)
    high = low+1
    inverse = lambda m: Fraction(limit-m, m)
    if y <= (limit-x)/interpolation(x, low, high, inverse):
        return True
    direct = lambda m: Fraction(m, limit-m)
    lower_y = limit-x/interpolation(x, low, high, direct)
    upper_y = limit-x/interpolation(x, 1, count, direct)
    scaled_required = count*count*coherence_squared
    if lower_y <= y <= upper_y:
        return scaled_required <= x*(limit-y)
    if y > upper_y:
        low, high = 1, count
    width_squared = (high-low)**2
    first = low*(limit-low)*(high-x)*(high-y)/width_squared
    second = high*(limit-high)*(x-low)*(y-low)/width_squared
    excess = scaled_required-first-second
    return excess <= 0 or excess**2 <= 4*first*second


def depth(p0, p1, coherence_squared):
    """Largest compatible receiver count. Return None for unbounded depth."""
    p0, p1, coherence_squared = parameters(p0, p1, coherence_squared)
    a,b = 1-p0,1-p1
    excess = coherence_squared-a*b
    if excess <= 0:
        return None
    lower = 1
    upper = ceil((a+b+1)/excess)+1
    while upper-lower > 1:
        trial = (lower+upper)//2
        if is_compatible(trial,p0,p1,coherence_squared):
            lower = trial
        else:
            upper = trial
    return lower


def run_reference_cases():
    F=Fraction
    assert depth(F(4,5),F(4,5),F(9,200)) == 82
    assert depth(F(47,80),F(47,80),F(7,40)) == 171
    assert depth(F(5,8),F(5,8),F(31,50)**2) == 3
    assert depth(1,F(1,2),F(1,2)) == 2
    assert depth(1,F(1,2),F(1,8)) == 5
    assert depth(F(4,5),F(4,5),F(1,25)) is None
    print("Six exact rational depths verified")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("rates", nargs="*", type=Fraction,
                        metavar="P0 P1 C_SQUARED")
    parser.add_argument("--receivers", type=int)
    args = parser.parse_args()
    if not args.rates and args.receivers is None:
        run_reference_cases()
        return
    if len(args.rates) != 3:
        parser.error("supply P0, P1, and squared coherence as rational numbers")
    if args.receivers is not None:
        compatible = is_compatible(args.receivers, *args.rates)
        print("Compatible" if compatible else "Incompatible")
    else:
        result = depth(*args.rates)
        print("Unbounded" if result is None else result)


if __name__ == "__main__":
    main()
