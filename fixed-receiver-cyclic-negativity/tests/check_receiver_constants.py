# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check odd receiver losses and thin-receiver rare tails with exact counts."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import prod


def check_odd_residue(p, d):
    """Count S=0 and radical content zero for Haar d-by-3 receiver frames."""
    vectors = list(product(range(p), repeat=d))
    half = d // 2
    pair = [[sum(x[i] * y[half + i] - x[half + i] * y[i]
                 for i in range(half)) % p for y in vectors] for x in vectors]
    loss_zero = primitive_radical = 0
    for x, y, z in product(range(len(vectors)), repeat=3):
        cofactor = pair[y][z], -pair[x][z], pair[x][y]
        if not any(cofactor):
            continue
        loss_zero += 1
        columns = vectors[x], vectors[y], vectors[z]
        if any(sum(cofactor[j] * columns[j][i] for j in range(3)) % p
               for i in range(d)):
            primitive_radical += 1
    q = Fraction(1, p)
    assert Fraction(loss_zero, p**(3*d)) == (1-q**3)*(1-q**d)
    assert Fraction(primitive_radical, loss_zero) == 1-q**(d-2)
    print(f"p={p}, receiver dimension {d}, odd surplus 3: {loss_zero} unit losses, "
          f"{primitive_radical} unit losses with primitive local radical")


def check_odd_first_lift():
    p, d = 2, 4
    residues = tuple(product(range(2), repeat=d))
    directions = tuple(tuple(i == j for i in range(d)) for j in range(d))
    zero = (0, 0, 0)

    def pairing(x, y):
        return sum(x[i]*y[i+2] - x[i+2]*y[i] for i in range(2))

    def gram(columns):
        x, y, z = columns
        return pairing(y,z), -pairing(x,z), pairing(x,y)

    count = primitive = Fraction(0)
    for columns in product(residues, repeat=3):
        base = gram(columns)
        if any(value % 2 for value in base):
            continue
        affine = {tuple((value // 2) % 2 for value in base)}
        for column in range(3):
            for direction in directions:
                changed = list(columns)
                changed[column] = tuple(x+2*y for x,y in zip(columns[column],direction))
                derivative = tuple(((u-v)//2) % 2 for u,v in zip(gram(changed),base))
                affine |= {tuple(x ^ y for x,y in zip(entry,derivative))
                           for entry in affine}
        nonzero = affine - {zero}
        count += Fraction(len(nonzero), len(affine))
        for kernel in nonzero:
            if any(sum(kernel[j]*columns[j][i] for j in range(3)) % 2
                   for i in range(d)):
                primitive += Fraction(1, len(affine))
    q = Fraction(1,p)
    assert count / p**(3*d) == (1-q**3)*(1-q**d)*(q**3+q**d)
    assert primitive / count == 1-q**(d-2)
    print("PASS first nonunit Pfaffian stratum, independent radical content")


def weighted_tail(p, s, lengths, threshold):
    """One-site receiver tail by splitting on its minimum-content column."""
    q = Fraction(1, p)
    valuations = [s - length for length in lengths]
    total = Fraction(0)
    for i, smallest in enumerate(valuations):
        for u in range(smallest, (s-threshold)//2 + 1):
            lower = [max(t, u + (j < i)) for j, t in enumerate(valuations)]
            winner_exponent = sum(w - t for w, t in zip(lower, valuations))
            winner = q**(2*winner_exponent) * (1-q**2)
            failed_bits = sum(max(0, s-threshold-u+1-w)
                              for j, w in enumerate(lower) if j != i)
            total += winner * (1-q**failed_bits)
    return total


def check_minors():
    for p, s, lengths in ((2, 2, (2, 1)), (2, 2, (2, 2, 1)),
                          (3, 2, (2, 1)), (2, 3, (3, 2))):
        column_choices = [
            list(product(range(0, p**s, p**(s-length)), repeat=2))
            for length in lengths
        ]
        normalizer = prod(map(len, column_choices))
        for threshold in range(1, s+1):
            count = sum(any((x*v-y*u) % p**(s-threshold+1)
                            for (x,y), (u,v) in combinations(columns,2))
                        for columns in product(*column_choices))
            assert Fraction(count, normalizer) == weighted_tail(p, s, lengths, threshold)
    print("PASS one-site conditional tail against direct weighted minors")


@cache
def phi(p, d):
    return prod(1 - Fraction(1, p**j) for j in range(1, d+1))


@cache
def step(p, delta, r, k):
    return (Fraction(1, p**(k*(k+delta))) * phi(p,r)*phi(p,r+delta)
            / (phi(p,k)*phi(p,k+delta)*phi(p,r-k)))


def rare_tail(p, delta, s, threshold, cutoff=6, product_terms=64):
    q = Fraction(1, p)

    def descend(track, mass):
        if track[-1] == 0 or len(track) == s:
            lengths = [sum(i < r for r in track) for i in range(track[0])]
            return mass * weighted_tail(p, s, lengths, threshold)
        return sum(descend(track+[k],mass*step(p,delta,track[-1],k))
                   for k in range(track[-1]+1))

    partial = sum(
        descend([r], q**(r*(r+delta))*phi(p,product_terms)/(phi(p,r)*phi(p,r+delta)))
        for r in range(cutoff+1)
    )
    phi_lower = phi(p,2)*(1-q**3/(1-q))
    rank_tail = (q**((cutoff+1)*(cutoff+1+delta))
                 / ((1-q**(2*cutoff+3+delta))*phi_lower**2))
    product_tail = q**(product_terms+1)/(1-q)
    return partial*(1-product_tail), partial+rank_tail


def check_coefficient():
    for p, delta, threshold in ((2,0,1),(2,1,1),(2,0,2),(3,0,1)):
        q = Fraction(1, p)
        predicted = (q**((delta+3)*threshold) * (1-q**(delta+2)) * (1-q**(delta+3))
                     / phi(p,2) * (1-q**2)/(1-q**(delta+5)))
        if (p,delta,threshold) == (2,0,1):
            assert predicted == Fraction(21,124)
        for s in (4, 6, 8):
            low, high = (value/q**((delta+1)*s)
                         for value in rare_tail(p,delta,s,threshold))
            assert high - low < q**(s+6)
            assert max(abs(low-predicted), abs(high-predicted)) < q**s
        print(f"p={p}, offset={delta}, threshold={threshold}: "
              f"scaled depth-8 interval [{float(low):.10g}, {float(high):.10g}], "
              f"coefficient {predicted}")


if __name__ == "__main__":
    for p, d in ((2,4), (2,6), (3,4)):
        check_odd_residue(p, d)
    check_odd_first_lift()
    check_minors()
    check_coefficient()
