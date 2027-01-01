# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for cyclic stabilizer measurement on one complete site."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def isotropic(left, right, sites, modulus):
    return sum(left[i] * right[sites + i] - left[sites + i] * right[i]
               for i in range(sites)) % modulus == 0


def span(basis, modulus):
    width = len(basis[0])
    return frozenset(
        tuple(sum(c * v[i] for c, v in zip(coefficients, basis)) % modulus
              for i in range(width))
        for coefficients in product(range(modulus), repeat=len(basis))
    )


def ququart_modules():
    """Deduplicate all directly enumerated independent generator pairs."""
    vectors = [v for v in product(range(4), repeat=4) if any(x % 2 for x in v)]
    residues = {v: tuple(x % 2 for x in v) for v in vectors}
    modules = {}
    for left, right in combinations(vectors, 2):
        if residues[left] == residues[right] or not isotropic(left, right, 2, 4):
            continue
        basis = (left, right)
        modules.setdefault(span(basis, 4), basis)
    return modules


ZERO = (0, 0, 0, 0)


def multiply_root(coefficients, exponent):
    """Multiply by a power of zeta_8 in Z[X]/(X^4+1)."""
    shifted = [0] * 4
    for i, coefficient in enumerate(coefficients):
        power = (i + exponent) % 8
        shifted[power % 4] = coefficient if power < 4 else -coefficient
    return tuple(shifted)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def projector_state(basis):
    """Apply exact commuting character projectors to a basis state."""
    for initial in range(16):
        state = [ZERO] * 16
        state[initial] = (1, 0, 0, 0)
        for x_a, x_b, z_a, z_b in basis:
            result = [ZERO] * 16
            for index, coefficient in enumerate(state):
                if coefficient == ZERO:
                    continue
                a, b = divmod(index, 4)
                exponent = 0
                for _ in range(4):
                    target = 4 * a + b
                    result[target] = add(result[target], multiply_root(coefficient, exponent))
                    exponent += 2 * (z_a * a + z_b * b) - 3 * (x_a * z_a + x_b * z_b)
                    a, b = (a + x_a) % 4, (b + x_b) % 4
            state = result
        if any(coefficient != ZERO for coefficient in state):
            return state
    raise AssertionError("No vector in the joint character space")


def norm_squared(state):
    """Exact squared norm as a + b sqrt(2) for vectors over Z[zeta_8]."""
    rational = 0
    irrational = 0
    for a, b, c, d in state:
        rational += a*a + b*b + c*c + d*d
        irrational += a*b + b*c + c*d - a*d
    return rational, irrational


def single_site_labels(state):
    """Test each Weyl operator for a common eigenphase of order dividing 8."""
    labels = set()
    for x, z in product(range(4), repeat=2):
        transformed = [
            multiply_root(state[(j - x) % 4], 2 * z * (j - x)) for j in range(4)
        ]
        if any(all(transformed[j] == multiply_root(state[j], exponent) for j in range(4))
               for exponent in range(8)):
            labels.add((x, z))
    return frozenset(labels)


def check_all_two_ququarts():
    module_counts = Counter()
    outcome_counts = Counter()
    for module, basis in ququart_modules().items():
        updated = frozenset((x_b, z_b) for x_a, x_b, _, z_b in module if x_a == 0)
        assert len(updated) == 4
        defect = int(all(not (x % 2 or z % 2) for x, z in updated))
        labels_supported_only_on_measured_site = sum(
            x_a == x_b == z_b == 0 for x_a, x_b, _, z_b in module
        )
        outcomes = 4 // labels_supported_only_on_measured_site
        state = projector_state(basis)
        slices = [state[4*j:4*(j + 1)] for j in range(4)]
        nonzero = [slice_ for slice_ in slices if any(c != ZERO for c in slice_)]
        assert len(nonzero) == outcomes
        assert len({norm_squared(slice_) for slice_ in nonzero}) == 1
        assert all(single_site_labels(slice_) == updated for slice_ in nonzero)
        module_counts[defect, outcomes] += 1
        outcome_counts[defect, outcomes] += len(nonzero)
    assert module_counts == {(0, 1): 6, (0, 2): 12, (1, 2): 6, (0, 4): 96}, module_counts
    print(f"120 two-ququart modules, (defect, supported outcomes): {sorted(module_counts.items())}")
    print(f"Exact check of all {sum(outcome_counts.values())} supported outcome states")


def theoretical_tail(p, s, sites, defect):
    """Probability of a defect at least defect in the uniform free orbit."""
    if defect == 0:
        return Fraction(1)
    count = sum(Fraction(1, p**(sites*r)) for r in range(defect, s - defect + 1))
    return Fraction(p**(sites - 1) - 1, (p**sites + 1) * p**(defect - 1)) * count


def check_primitive_pairs(p, s, sites):
    """Compute quotient torsion directly for every primitive measurement direction.

    Fix the initial label group to all vectors of the form (0,y). For a
    measurement direction (x,z), enumerate the kernel of y dot x and the
    subgroup generated by multiples of (x,z) whose x component vanishes.
    Count elements of the quotient killed by each power of p. These counts
    determine its abstract cyclic decomposition independently of the formula.
    """
    modulus = p**s
    vectors = tuple(product(range(modulus), repeat=sites))
    counts = Counter()
    joint_counts = Counter()
    for x in vectors:
        kernel = [y for y in vectors if sum(v*w for v, w in zip(x, y)) % modulus == 0]
        scalars = [a for a in range(modulus) if all(a*v % modulus == 0 for v in x)]
        valuation = next(r for r in range(s + 1) if len(scalars) == p**r)
        tested_primitivity = valuation == 0
        cached = {}
        for z in vectors:
            if not tested_primitivity and not any(v % p for v in z):
                continue
            relation = frozenset(tuple(a*v % modulus for v in z) for a in scalars)
            if relation not in cached:
                assert relation.issubset(kernel)
                torsion = tuple(
                    sum(tuple(power*v % modulus for v in y) in relation for y in kernel)
                    // len(relation)
                    for power in (p**j for j in range(1, s + 1))
                )
                profiles = {
                    tuple(p**(j*(sites - 2) + min(j, defect) + min(j, s-defect))
                          for j in range(1, s + 1)): defect
                    for defect in range(s//2 + 1)
                }
                assert len(profiles) == s//2 + 1
                cached[relation] = profiles[torsion]
            counts[cached[relation]] += 1
            joint_counts[valuation, cached[relation]] += 1
    volume = modulus**(2*sites) - (modulus // p)**(2*sites)
    assert sum(counts.values()) == volume
    for defect in range(s//2 + 1):
        expected = theoretical_tail(p, s, sites, defect) - theoretical_tail(p, s, sites, defect + 1)
        assert Fraction(counts[defect], volume) == expected, (p, s, sites, counts, expected)
    for valuation in range(s + 1):
        observed = sum(joint_counts[valuation, j] for j in range(s//2 + 1))
        if valuation == 0:
            mass = Fraction(p**sites, p**sites + 1)
        elif valuation == s:
            mass = Fraction(1, (p**sites + 1) * p**(sites*(s-1)))
        else:
            mass = Fraction(p**sites - 1, (p**sites + 1) * p**(sites*valuation))
        assert Fraction(observed, volume) == mass
        for defect in range(1, s//2 + 1):
            conditional_tail = Fraction(0)
            if defect <= min(valuation, s - valuation):
                conditional_tail = Fraction(
                    p**(sites - 1) - 1, (p**sites - 1) * p**(defect - 1)
                )
            joint_tail = sum(joint_counts[valuation, j] for j in range(defect, s//2 + 1))
            assert Fraction(joint_tail, observed) == conditional_tail
    print(f"Z/{modulus}, {sites} sites, {volume} primitive directions: {sorted(counts.items())}")


if __name__ == "__main__":
    check_all_two_ququarts()
    for parameters in ((2, 2, 2), (2, 3, 2), (2, 4, 2), (3, 2, 2), (2, 2, 3)):
        check_primitive_pairs(*parameters)
