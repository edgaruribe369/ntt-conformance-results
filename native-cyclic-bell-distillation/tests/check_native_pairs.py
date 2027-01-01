# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check native ququart extraction and the rectangular Smith-height law."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt, prod


def add(x, y, modulus):
    return tuple((a + b) % modulus for a, b in zip(x, y))


def multiples(vector, modulus):
    return [tuple(k * a % modulus for a in vector) for k in range(modulus)]


def adjoin(module, vector, modulus):
    return frozenset(add(x, y, modulus) for x in module
                     for y in multiples(vector, modulus))


def span(generators, modulus):
    module = frozenset({(0, 0, 0, 0)})
    for vector in generators:
        module = adjoin(module, vector, modulus)
    return module


def local_pairing(x, y, site):
    k = 2 * site
    return x[k + 1] * y[k] - x[k] * y[k + 1]


def total_pairing(x, y):
    return local_pairing(x, y, 0) + local_pairing(x, y, 1)


def native_pairs(module, prime):
    # One cyclic site on each party: a nonzero mod-p alternating form
    # has rank two precisely when the local image spans the residue plane.
    residue = {(x[0] % prime, x[1] % prime) for x in module}
    return int(len(residue) == prime**2)


@cache
def commutator_root(module, modulus):
    radical = sum(all(local_pairing(x, y, 0) % modulus == 0 for y in module)
                  for x in module)
    assert len(module) % radical == 0
    square = len(module) // radical
    result = isqrt(square)
    assert result**2 == square
    return result


def measure_local(module, measurement, modulus):
    commuting = frozenset(x for x in module
                          if total_pairing(x, measurement) % modulus == 0)
    return adjoin(commuting, measurement, modulus)


def isotropic_modules(modulus):
    labels = tuple(product(range(modulus), repeat=4))
    trivial = frozenset({labels[0]})
    seen = {trivial}
    queue = [trivial]
    # Store orthogonal tests once, since every candidate lies in this set.
    orthogonal = {
        w: frozenset(v for v in labels if total_pairing(w, v) % modulus == 0)
        for w in labels
    }
    for module in queue:
        for vector in labels:
            if vector not in module and module <= orthogonal[vector]:
                extension = adjoin(module, vector, modulus)
                if extension not in seen:
                    seen.add(extension)
                    queue.append(extension)
    return queue


def check_native_ququarts():
    modulus = 4
    bell = span(((1, 0, 1, 0), (0, 1, 0, -1)), modulus)
    mixed = span(((1, 0, 1, 0), (0, 2, 0, -2)), modulus)
    encoded = span(((2, 0, 2, 0), (0, 1, 0, -1), (0, 2, 0, 0)), modulus)
    assert [native_pairs(x, 2) for x in (bell, mixed, encoded)] == [1, 0, 0]
    assert len(bell & mixed) == 8
    assert len(bell & encoded) == 8
    assert len(mixed) == 8
    assert len(encoded) == 16

    # Exact density for 1/2 of each maximally entangled shift 0 and 2:
    # after splitting x=e+2t it has a pure parity Bell factor and a
    # classical correlated quotient-bit factor in the X basis.
    for x, y, xp, yp in product(range(modulus), repeat=4):
        direct = Fraction(sum((y-x) % 4 == shift and (yp-xp) % 4 == shift
                              for shift in (0, 2)), 8)
        parity = Fraction(1, 2) if x % 2 == y % 2 and xp % 2 == yp % 2 else 0
        flags = Fraction(1, 4) if (x//2 + y//2 - xp//2 - yp//2) % 2 == 0 else 0
        assert direct == parity * flags
    for exponent in range(3):
        scale = 2**(2-exponent)
        module = span(((1, 0, 1, 0), (0, scale, 0, -scale)), modulus)
        assert commutator_root(module, modulus) == 2**exponent
        assert Fraction(len(module & bell), 16) == Fraction(2**exponent, 4)
    print("PASS exact native Bell and encoded ququart examples, fidelity 1/2")

    modules = isotropic_modules(modulus)
    local_measurements = [(x, z, 0, 0) for x, z in product(range(modulus), repeat=2)]
    local_measurements += [(0, 0, x, z) for x, z in product(range(modulus), repeat=2)]
    counts = Counter()
    for module in modules:
        before = native_pairs(module, 2)
        # Assume compatible phases for the largest possible stabilizer
        # overlap. Incompatible phases can only give zero.
        fidelity = Fraction(len(module & bell), 16)
        assert fidelity <= Fraction(1, 2**(1-before))
        root = commutator_root(module, modulus)
        assert fidelity <= Fraction(root, 4)
        for measurement in local_measurements:
            updated = measure_local(module, measurement, modulus)
            after = native_pairs(updated, 2)
            assert after <= before
            assert commutator_root(updated, modulus) <= root
            counts[before, after] += 1
    print(f"PASS {len(modules)} isotropic ququart subgroups and "
          f"{sum(counts.values())} local measurement updates")


def check_ququart_frame_example():
    modulus = 4
    labels = tuple(product(range(modulus), repeat=4))
    primitive = [x for x in labels if any(t % 2 for t in x)]
    counts = Counter()
    for u in primitive:
        for v in primitive:
            if all((x-y) % 2 == 0 for x, y in zip(u, v)):
                continue
            if total_pairing(u, v) % modulus:
                continue
            counts[local_pairing(u, v, 0) % modulus] += 1
    assert counts == {0: 3456, 1: 2304, 2: 3456, 3: 2304}
    odd = (counts[1] + counts[3]) / Fraction(sum(counts.values()))
    assert odd == Fraction(2, 5)
    # At c=2, A=B=1, the (2,2) profile requires two initial
    # deficiencies then zero residual binary rank, each exactly counted.
    field_deficiency_two = Fraction(15**2, prod(2**i+1 for i in range(1, 5)))
    length_two_twice = field_deficiency_two / 16
    assert length_two_twice * odd == Fraction(1, 408)
    print("PASS 11,520 primitive isotropic ququart frames and finite native yield 1/408")

@cache
def phi(p, n):
    return prod((1 - Fraction(1, p**i) for i in range(1, n + 1)), start=Fraction(1))


@cache
def rank_transition(p, delta, columns, nullity):
    return Fraction(1, p**(nullity * (nullity + delta))) * (
        phi(p, columns) * phi(p, columns + delta)
        / (phi(p, columns-nullity) * phi(p, nullity) * phi(p, delta+nullity))
    )


def height_path(p, delta, s, cutoff):
    # Omits the common infinite-product factor Phi_infinity, which
    # cancels when comparing the path to the closed height formula.
    distribution = {
        r: Fraction(1, p**(r*(r+delta))) / (phi(p, r)*phi(p, delta+r))
        for r in range(cutoff + 1)
    }
    for _ in range(1, s):
        new = defaultdict(Fraction)
        for columns, mass in distribution.items():
            for r in range(columns + 1):
                new[r] += mass * rank_transition(p, delta, columns, r)
        assert sum(new.values()) == sum(distribution.values())
        distribution = new
    tail = Fraction(16, p**((cutoff+1)*(cutoff+1+delta))) / (
        1 - Fraction(1, p**(2*cutoff+3+delta))
    )
    return distribution, tail


def height_factor(p, delta, s, r):
    return Fraction(1, p**(s*r*(r+delta))) * (
        phi(p, delta+2*r) / (phi(p, r)*phi(p, delta+r))
    )


def check_height_formula():
    cutoff = 12
    checks = 0
    for p in (2, 3, 5):
        for delta in range(4):
            for s in range(1, 6):
                weights, error = height_path(p, delta, s, cutoff)
                for r in range(5):
                    top, missing = height_path(p, delta+2*r, s, cutoff)
                    multiplier = height_factor(p, delta, s, r)
                    left = weights[r]
                    right = multiplier * top[0]
                    assert left <= right + multiplier*missing
                    assert right <= left + error
                    checks += 1
    print(f"PASS {checks} rational enclosures of the exact Smith-height formula")
    expected = phi(2, 4) / phi(2, 2)**2 * Fraction(1, 2)
    narrow_expected = expected * Fraction(3, 4)
    assert expected == Fraction(35, 32)
    assert narrow_expected == Fraction(105, 128)
    # In the width model, integrate the probability of a nonzero
    # alternating form over the surviving full-length count:
    # the zero form has probability p^{-r(r-1)/2}.
    for depth in (1, 2, 4, 6):
        weights, tail = height_path(2, 0, depth, cutoff)
        lo = sum(mass * (1-Fraction(1, 2**(r*(r-1)//2)))
                 for r, mass in weights.items())
        product_lo = phi(2, 64) * (1-Fraction(1, 2**64))
        product_hi = phi(2, 64)
        lower = 2**(4*depth) * lo * product_lo
        upper = 2**(4*depth) * (lo + tail) * product_hi
        assert lower <= expected + Fraction(3, 2**(5*depth))
        assert upper >= expected - Fraction(3, 2**(5*depth))
        narrow_sum = sum(
            mass * (1-Fraction(1, 2**r)) * (1-Fraction(1, 2**(r-1)))
            for r, mass in weights.items() if r >= 2
        )
        narrow_lower = 2**(4*depth) * narrow_sum * product_lo
        narrow_upper = 2**(4*depth) * (narrow_sum + tail) * product_hi
        assert narrow_lower <= narrow_expected + Fraction(3, 2**(5*depth))
        assert narrow_upper >= narrow_expected - Fraction(3, 2**(5*depth))
        print(f"binary balanced depth {depth} scaled native yield "
              f"[{float(lower):.10g}, {float(upper):.10g}]; fixed receiver "
              f"[{float(narrow_lower):.10g}, {float(narrow_upper):.10g}]")
    print("PASS binary balanced coefficient 35/32 for one native Bell pair")


if __name__ == "__main__":
    check_native_ququarts()
    check_ququart_frame_example()
    check_height_formula()
