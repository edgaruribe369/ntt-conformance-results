# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact verification of phase-setting support budgets."""
from fractions import Fraction
from itertools import combinations
from math import lcm


def dot(x, y):
    return (x & y).bit_count() % 2


def swap(x, m):
    return ((x & ((1 << m) - 1)) << m) | (x >> m)


def bracket(x, y, m):
    return dot(x, swap(y, m))


def direct_minimum(m, gamma, p):
    """Minimize the direct average of conjugated original Pauli eigenvalues."""
    d = 1 << (2 * m)
    assert sum(p.values()) == 1
    assert min(p.values()) > 0
    denominator = lcm(*(q.denominator for q in p.values()))
    weighted = [(a, int(q * denominator)) for a, q in p.items()]
    # Base eigenvalues in units of L, with a second integer scaling.
    bulk = gamma.denominator
    axis = bulk + gamma.numerator
    minimum = axis * denominator
    for u in range(1, d):
        target = swap(u, m)
        moves = [(a if dot(u, a) else 0, w) for a, w in weighted]
        for v in range(d):
            total = 0
            for shift, weight in moves:
                rotated = v ^ shift
                if not dot(u, rotated):
                    total += weight * (axis if rotated in (0, target) else bulk)
            minimum = min(minimum, total)
    return Fraction(minimum, bulk * denominator)


def d_minus_two_allocation(m, gamma):
    d = 1 << (2 * m)
    quarter = d // 4
    # Branch 1 and 2 come from balancing the even bound with the
    # odd bound through, respectively, a two-endpoint or one-endpoint pair.
    w = (quarter + 2 * gamma) / (
        4 * quarter**2 + 7 * quarter * gamma - 6 * quarter
        + 2 * gamma**2 - 4 * gamma
    )
    eps_one = (gamma - 2) * w
    eps_two = (gamma - 2) / (gamma - 2 + 4 * quarter * (gamma - 1) / gamma)
    eps = min(eps_one, eps_two)
    y = (1 + eps) / 2
    b = max(y / (2 * (quarter + gamma)), eps / gamma)
    w = (1 - y) / quarter - b
    z = gamma * (w - b)
    assert w / 2 <= b < w
    assert (eps_one >= eps_two) == (gamma * (gamma - 2) >= 2 * quarter)
    p = {0: 2 * w + gamma * b, 3: z}
    for a in range(4, d):
        p[a] = b if bracket(a, 1, m) ^ bracket(a, 2, m) else w
    assert len(p) == d - 2
    return y, p


def check_dense():
    cases = [(2, Fraction(24, 7)), (2, Fraction(4)), (2, Fraction(5)),
             (3, Fraction(3)), (3, Fraction(104, 11)), (4, Fraction(560, 19))]
    values = (Fraction(26, 47), Fraction(4, 7), Fraction(47, 79),
              Fraction(323, 635), Fraction(2579, 4625), Fraction(50251, 91367))
    for (m, gamma), expected in zip(cases, values):
        target, p = d_minus_two_allocation(m, gamma)
        actual = direct_minimum(m, gamma, p)
        assert actual == target == expected, (m, gamma, target, actual)
        print(f"d={1 << (2 * m)}, gamma={gamma}, M/L={actual}")


def check_puncturing():
    m = 3
    d = 1 << (2 * m)
    for gamma in (Fraction(1, 3), Fraction(104, 11)):
        for size in (2, 4, 8):
            t = 1 / (d - Fraction(size, 2) + gamma)
            p = {0: 1 - (d - size) * t, **dict.fromkeys(range(size, d), t)}
            expected = (Fraction(d - size, 2) + gamma) * t
            assert direct_minimum(m, gamma, p) == expected
    for omitted in ((0,), (1, 3), (0, 1, 8)):
        k = d - len(omitted)
        p = {a: Fraction(1, k) for a in range(d) if a not in omitted}
        assert direct_minimum(m, Fraction(104, 11), p) == Fraction(k - len(omitted), 2 * k)


def check_nine_cap():
    """Verify the three-row certificates by direct size-seven complement enumeration."""
    full = set(range(16))
    nonzero = full - {0}
    planes = {tuple(sorted((h, k, h ^ k))) for h, k in combinations(nonzero, 2)}
    assert len(planes) == 35
    cosets = []
    for plane in sorted(planes):
        grouped = {}
        for v in range(16):
            word = tuple(bracket(v, h, 2) for h in plane)
            grouped[word] = grouped.get(word, 0) | (1 << v)
        assert len(grouped) == 4 and all(bits.bit_count() == 4 for bits in grouped.values())
        cosets.extend((bits, tuple(h for h, bit in zip(plane, word) if bit))
                      for word, bits in grouped.items())
    checked = 0
    for complement in combinations(range(16), 7):
        bits = sum(1 << v for v in complement)
        missing = {v ^ w for v, w in combinations(complement, 2) if bracket(v, w, 2)}
        assert any(flat & bits == flat and all(h in missing for h in required)
                   for flat, required in cosets), complement
        checked += 1
    assert checked == 11440
    print(f"Verified three-row certificates for all {checked} size-seven omissions")


def check_dimension_sixteen():
    gamma = Fraction(24, 7)
    forms = {
        Fraction(0): dict.fromkeys((0, 1, 2, 4), Fraction(1, 4)),
        Fraction(1, 5): dict.fromkeys((0, 1, 2, 4, 8), Fraction(1, 5)),
        Fraction(1, 3): dict.fromkeys((0, 1, 2, 4, 8, 15), Fraction(1, 6)),
        Fraction(1, 2): {a: Fraction(1, 4) if a == 0 else Fraction(1, 12)
                         for a in range(16) if dot(a & 3, a >> 2) == 0},
        Fraction(33, 61): {0: Fraction(19, 61), **dict.fromkeys(range(4, 16), Fraction(7, 122))},
        Fraction(73, 129): {0: Fraction(31, 129), **dict.fromkeys(range(1, 15), Fraction(7, 129))},
        Fraction(13, 20): {0: Fraction(11, 32), **dict.fromkeys(range(1, 16), Fraction(7, 160))},
    }
    for y, p in forms.items():
        assert direct_minimum(2, gamma, p) == y


if __name__ == "__main__":
    check_nine_cap()
    check_dimension_sixteen()
    check_puncturing()
    check_dense()
