#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the composite recovery bound and circuits on cyclic Weyl labels."""

from fractions import Fraction
from itertools import product
from random import Random


def span(generators, d, dim):
    group = {(0,) * dim}
    for g in generators:
        group = {
            tuple((a + k * b) % d for a, b in zip(v, g))
            for v in group
            for k in range(d)
        }
    return group


def unit(sites, index, axis):
    out = [0] * (2 * sites)
    out[2 * index + axis] = 1
    return tuple(out)


def bell_generators(sites, first, second, power, d):
    x = [0] * (2 * sites)
    z = [0] * (2 * sites)
    x[2 * first] = x[2 * second] = power
    z[2 * first + 1] = power
    z[2 * second + 1] = (-power) % d
    return tuple(x), tuple(z)


def sum_gate(v, control, target, c, d):
    y = list(v)
    y[2 * target] = (v[2 * target] + c * v[2 * control]) % d
    y[2 * control + 1] = (v[2 * control + 1] - c * v[2 * target + 1]) % d
    return tuple(y)


def fourier(v, t, d):
    y = list(v)
    y[2 * t], y[2 * t + 1] = (-v[2 * t + 1]) % d, v[2 * t]
    return tuple(y)


def shear(v, t, a, d):
    y = list(v)
    y[2 * t + 1] = (y[2 * t + 1] + a * y[2 * t]) % d
    return tuple(y)


def commutator(u, v, d):
    return sum(u[i] * v[i + 1] - u[i + 1] * v[i] for i in range(0, len(u), 2)) % d


def retained(generators, n, q, d):
    sites = 2 * n + q
    return {
        v[:4 * n] for v in span(generators, d, 2 * sites)
        if not any(v[4 * n:])
    }


def phase_aligned_fidelity(target_generators, target, other, d):
    intersection = len(target & other)
    centralizer = sum(
        all(not commutator(v, u, d) for u in target_generators)
        for v in other
    )
    return Fraction(intersection**2, len(target) * centralizer)


def achieved(n, q, t):
    d = t * t
    sites = 2 * n + q
    gens = []
    for i in range(n):
        relay = n + i
        x, z = bell_generators(sites, i, relay, 1, d)
        if i < q:
            env = 2 * n + i
            for v in [x, z]:
                v = sum_gate(v, i, env, t, d)
                v = sum_gate(v, env, i, -t, d)
                gens.append(v)
        else:
            gens.append(z)
    for i in range(n, q):
        gens.append(unit(sites, 2 * n + i, 1))
    return retained(gens, n, q, d)


def random_ancilla(sites, n, d, rng):
    gens = []
    for i in range(n, sites):
        # On a single site, X^a and Z^(d/a) commute and yield a pure
        # stabilizer state for every divisor a of d.
        a = rng.choice([v for v in range(1, d + 1) if d % v == 0])
        for axis, coefficient in [(0, a), (1, d // a)]:
            u = unit(sites, i, axis)
            gens.append(tuple(coefficient * x % d for x in u))
    for _ in range(30):
        i, j = rng.sample(range(sites), 2)
        c = rng.randrange(d)
        gate = rng.randrange(3)
        if gate == 0:
            gens = [sum_gate(v, i, j, c, d) for v in gens]
        elif gate == 1:
            gens = [fourier(v, i, d) for v in gens]
        else:
            gens = [shear(v, i, c, d) for v in gens]
    return gens


def main():
    rng = Random(28790)
    cases = 0
    for t in [2, 3, 4]:
        d = t * t
        for n, q in [(1, 0), (1, 1), (2, 0), (2, 1)]:
            if t == 4 and n == 2 and q == 1:
                continue
            target_generators = [
                g for i in range(n)
                for g in bell_generators(2 * n, i, i + n, t, d)
            ]
            target = span(target_generators, d, 4 * n)
            bound = Fraction(1, d ** max(n - q, 0))
            assert phase_aligned_fidelity(
                target_generators, target, achieved(n, q, t), d
            ) == bound
            for _ in range(20):
                gens = random_ancilla(2 * n + q, n, d, rng)
                assert phase_aligned_fidelity(
                    target_generators, target, retained(gens, n, q, d), d
                ) <= bound
                cases += 1
    print(f"{cases} random cyclic label checks; explicit circuits attain every tested bound.")


if __name__ == "__main__":
    main()
