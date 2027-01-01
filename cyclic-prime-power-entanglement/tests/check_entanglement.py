# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact module and ququart state checks for prime-power entanglement."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def pairing(left, right, n, modulus):
    return sum(left[i]*right[n+i]-left[n+i]*right[i] for i in range(n)) % modulus


def span(basis, modulus):
    return frozenset(
        tuple(sum(c*row[i] for c, row in zip(coefficients, basis)) % modulus
              for i in range(len(basis[0])))
        for coefficients in product(range(modulus), repeat=len(basis))
    )


def brute_two_ququart_modules():
    """Enumerate independent isotropic basis pairs directly modulo four."""
    nonzero = [v for v in product(range(4), repeat=4) if any(x % 2 for x in v)]
    visited = set()
    for a, b in combinations(nonzero, 2):
        if tuple(x % 2 for x in a) == tuple(x % 2 for x in b):
            continue
        if pairing(a, b, 2, 4):
            continue
        submodule = span((a, b), 4)
        if submodule not in visited:
            visited.add(submodule)
            yield (a, b), submodule


def field_bases(n):
    """Generate binary isotropic spaces by direct subspace extension."""
    states = {frozenset((0,)): ()}
    for _ in range(n):
        next_states = {}
        for space, basis in states.items():
            for w in range(1, 1 << (2*n)):
                if w in space:
                    continue
                vector = bits(w, 2*n)
                if any(pairing(vector, v, n, 2) for v in basis):
                    continue
                enlarged = space | {u ^ w for u in space}
                next_states.setdefault(enlarged, (*basis, vector))
        states = next_states
    return states.values()


def bits(label, width):
    return tuple((label >> i) & 1 for i in range(width))


def symplectic_frame(field_basis, n, modulus):
    """Build and lift a symplectic frame, preserving the field basis."""
    dual = []
    for i in range(n):
        candidate = next(w for w in product(range(2), repeat=2*n)
                         if all(pairing(v, w, n, 2) == int(i == j)
                                for j, v in enumerate(field_basis))
                         and all(not pairing(v, w, n, 2) for v in dual))
        dual.append(candidate)
    pairs = [[e, f] for e, f in zip(field_basis, dual)]
    for i, pair in enumerate(pairs):
        e, f = pair
        scale = pow(pairing(e, f, n, modulus), -1, modulus)
        f = tuple(scale*x % modulus for x in f)
        pair[1] = f
        for other in pairs[i+1:]:
            for j, v in enumerate(other):
                right = pairing(v, f, n, modulus)
                left = pairing(v, e, n, modulus)
                other[j] = tuple((u-right*x+left*y) % modulus for u, x, y in zip(v, e, f))
    return tuple(pair[0] for pair in pairs), tuple(pair[1] for pair in pairs)


def chart_modules(n, modulus):
    """Enumerate all lifts through unadapted binary symplectic frames."""
    indices = tuple((i, j) for i in range(n) for j in range(i, n))
    for field_basis in field_bases(n):
        e, f = symplectic_frame(field_basis, n, modulus)
        for entries in product(range(0, modulus, 2), repeat=len(indices)):
            symmetric = [[0]*n for _ in range(n)]
            for (i, j), value in zip(indices, entries):
                symmetric[i][j] = symmetric[j][i] = value
            basis = tuple(tuple((e[i][r]+sum(symmetric[i][j]*f[j][r]
                                             for j in range(n))) % modulus
                                for r in range(2*n)) for i in range(n))
            yield basis, span(basis, modulus)


def log_two(value):
    assert value > 0 and not value & (value-1)
    return value.bit_length()-1


def measure_local(submodule, a, b, modulus):
    n = a+b
    local = sum(not any(v[a:n]) and not any(v[n+a:]) for v in submodule)
    return log_two(modulus)*a-log_two(local)


def entanglement_from_mod_p(basis, a, b):
    subspace = span(tuple(tuple(x % 2 for x in v) for v in basis), 2)
    return measure_local(subspace, a, b, 2)


def matrix_log_image(matrix, cols, modulus):
    image = {tuple(sum(x*y for x, y in zip(row, v)) % modulus for row in matrix)
             for v in product(range(modulus), repeat=cols)}
    return log_two(len(image))


def predicted(a, b, modulus):
    n = a+b
    field_counts = Counter()
    for basis in field_bases(n):
        field_counts[entanglement_from_mod_p(basis, a, b)] += 1
    counts = Counter()
    fiber_size = (modulus//2)**(n*(n+1)//2)
    for e, count in field_counts.items():
        u, v = a-e, b-e
        residual_size = modulus//2
        per_matrix = count*fiber_size//residual_size**(u*v)
        assert per_matrix * residual_size**(u*v) == count*fiber_size
        for entries in product(range(residual_size), repeat=u*v):
            matrix = [entries[i*u:(i+1)*u] for i in range(v)]
            entropy = log_two(modulus)*e+matrix_log_image(matrix, u, residual_size)
            counts[e, entropy] += per_matrix
    return counts


ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def subtract(left, right):
    return tuple(a-b for a, b in zip(left, right))


def root_shift(number, times):
    """Multiply in Z[zeta_8], using zeta_8^4 = -1."""
    moved = [0]*4
    for i, coefficient in enumerate(number):
        power = (times+i) % 8
        moved[power % 4] = coefficient if power < 4 else -coefficient
    return tuple(moved)


def multiply(left, right):
    out = ZERO
    for i, coefficient in enumerate(right):
        out = add(out, tuple(coefficient*x for x in root_shift(left, i)))
    return out


def conjugate(number):
    return (number[0], -number[3], -number[2], -number[1])


def sum_ring(elements):
    total = ZERO
    for element in elements:
        total = add(total, element)
    return total


def ququart_state(basis):
    """Apply the two commuting exact Pauli projector sums to a basis ket."""
    for initial in range(16):
        state = [ZERO]*16
        state[initial] = ONE
        for x0, x1, z0, z1 in basis:
            vector = [ZERO]*16
            for j, coeff in enumerate(state):
                if coeff == ZERO:
                    continue
                a, b = divmod(j, 4)
                shift = 0
                for _ in range(4):
                    target = 4*a+b
                    vector[target] = add(vector[target], root_shift(coeff, shift))
                    shift += 2*(z0*a+z1*b)-3*(z0*x0+z1*x1)
                    a, b = (a+x0) % 4, (b+x1) % 4
            state = vector
        if any(x != ZERO for x in state):
            return state
    raise AssertionError("Expected a one-dimensional joint eigenspace")


def check_flat_ququart_spectrum(basis, rank):
    state = ququart_state(basis)
    rho = [[sum_ring(multiply(state[4*i+b], conjugate(state[4*j+b]))
                    for b in range(4)) for j in range(4)] for i in range(4)]
    trace = sum_ring(rho[i][i] for i in range(4))
    assert trace != ZERO
    for i in range(4):
        for j in range(4):
            square = sum_ring(multiply(rho[i][k], rho[k][j]) for k in range(4))
            assert tuple(rank*x for x in square) == multiply(trace, rho[i][j])


def check(a, b, modulus, brute=False):
    observed = Counter()
    iterator = brute_two_ququart_modules() if brute else chart_modules(a+b, modulus)
    for basis, module in iterator:
        e = entanglement_from_mod_p(basis, a, b)
        entropy = measure_local(module, a, b, modulus)
        if brute:
            check_flat_ququart_spectrum(basis, 2**entropy)
        observed[e, entropy] += 1
    assert observed == predicted(a, b, modulus), (observed, predicted(a, b, modulus))
    purity = sum(Fraction(count, 2**entropy) for (_, entropy), count in observed.items())
    purity /= sum(observed.values())
    predicted_purity = Fraction(1, modulus**a) * (
        1 + Fraction(2**(2*a)-1, 2**(a+b)+1)
        * sum(Fraction(2)**((a-b)*j) for j in range(log_two(modulus)))
    )
    assert purity == predicted_purity
    print(f"Z/{modulus} ({a},{b}): {sum(observed.values())} modules, {sorted(observed.items())}",
          flush=True)
    return observed


def check_bell_coupling_mod_eight():
    """Count the B projection when a Bell pair couples to two local modes."""
    # Coordinate order is (x_A0, x_A1, x_B0, x_B1, z_A0, z_A1, z_B0, z_B1).
    def vector(*entries):
        return tuple(dict(entries).get(i, 0) for i in range(8))

    e = (
        vector((0, 1), (2, 1)), vector((4, 1), (6, -1)),
        vector((1, 1)), vector((3, 1)),
    )
    f = (vector((4, 1)), vector((2, 1)), vector((5, 1)), vector((7, 1)))
    observed = Counter()
    entropies_with_zero_direct_coupling = set()
    for i, j, k, h in product(range(0, 8, 2), repeat=4):
        symmetric = ((0, i, 0, j), (i, 0, k, 0), (0, k, 0, h), (j, 0, h, 0))
        basis = tuple(tuple((e[row][column] + sum(symmetric[row][col]*f[col][column]
                                                   for col in range(4))) % 8
                            for column in range(8)) for row in range(4))
        for left, right in combinations(basis, 2):
            assert pairing(left, right, 4, 8) == 0
        projection = tuple(tuple(v[index] for index in (2, 3, 6, 7)) for v in basis)
        entropy = log_two(len(span(projection, 8))) - 6
        observed[entropy] += 1
        if h == 0:
            entropies_with_zero_direct_coupling.add(entropy)
    assert observed == {3: 64, 4: 64, 5: 128}
    assert entropies_with_zero_direct_coupling == {3, 4}
    print(f"Z/8 (2,2), 256 Bell and local couplings: {sorted(observed.items())}")


if __name__ == "__main__":
    direct = check(1, 1, 4, brute=True)
    assert direct == {(0, 0): 36, (0, 1): 36, (1, 2): 48}
    assert direct == check(1, 1, 4)
    check(1, 1, 8)
    check(1, 2, 4)
    check_bell_coupling_mod_eight()
    print("PASS exact isotropic modules, physical ququart spectra, and Smith distribution")
