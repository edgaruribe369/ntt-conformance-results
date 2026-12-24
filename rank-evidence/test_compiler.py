# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check elimination with independently enumerated finite-field kernels."""

from itertools import combinations, product
import json
from random import Random

from migration_rank import Evidence, Field, Obligation


def dot(left, right, modulus):
    return sum(x * y for x, y in zip(left, right)) % modulus


def kernel(rows, vectors, modulus):
    return frozenset(v for v in vectors if all(dot(v, row, modulus) == 0 for row in rows))


def basis_rows(basis):
    return tuple(row for _, row in basis)


def cases(seed, count):
    rng = Random(seed)
    for _ in range(count):
        n, d = rng.randrange(6), rng.randrange(4)
        q = rng.choice((2, 3, 5))
        parents = [tuple(i for i in range(j) if rng.random() < 0.3) for j in range(n)]
        ideals = [
            frozenset(i for i in range(n) if bits >> i & 1)
            for bits in range(1 << n)
            if all(all(bits >> p & 1 for p in parents[i]) for i in range(n) if bits >> i & 1)
        ]
        forced = rng.choice(ideals) if rng.random() < 0.4 else frozenset()
        all_gates = tuple(g for g in ideals if forced <= g)

        def rows():
            return tuple(tuple(rng.randrange(q) for _ in range(d)) for _ in range(rng.randrange(4)))

        obligations = tuple(
            Obligation(frozenset(i for i in range(n) if rng.random() < 0.4), rows())
            for _ in range(rng.randrange(6))
        )
        yield Field(q, d), parents, rows(), obligations, forced, all_gates


def test_one(case, report):
    field, parents, existing, obligations, forced, gates = case
    problem = Evidence(field, parents, existing, obligations, forced)
    compilation = problem.compile()
    vectors = tuple(product(range(field.q), repeat=field.dimension))

    def rows_at(gate):
        return existing + tuple(
            row for ob in obligations if not ob.exits & gate for row in ob.rows
        )

    actual = {g: kernel(rows_at(g), vectors, field.q) for g in gates}
    recomputed = {
        g: kernel(existing + basis_rows(problem.space(g)), vectors, field.q) for g in gates
    }
    assert actual == recomputed
    report["gate_kernel_checks"] += len(gates)
    report["nonempty_forced_cores"] += bool(forced)

    exact, submodular = True, True
    for g, h in combinations(gates, 2):
        exact &= actual[g] & actual[h] == actual[g & h]
        submodular &= len(actual[g]) * len(actual[h]) <= len(actual[g & h]) * len(actual[g | h])
        report["feasible_gate_pair_checks"] += 1

    negative = list(problem.negative_diamonds(gates))
    assert (not negative) == submodular
    report["negative_diamond_witnesses"] += len(negative)
    assert (compilation.failure is None) == exact
    if compilation.failure:
        fail = compilation.failure
        gate = frozenset(fail["gate"])
        assert gate in gates
        assert not gate & obligations[fail["obligation"]].exits
        v = fail["dual_witness"]
        assert v not in actual[gate]
        assert all(dot(v, row, field.q) == 0 for row in existing)
        assert all(dot(v, row, field.q) == 0 for row in compilation.constant)
        for event in problem.events - gate:
            assert all(dot(v, row, field.q) == 0 for row in compilation.singleton[event])
        report["compiler_failure_witnesses"] += 1
    else:
        for g in gates:
            compiled = basis_rows(problem.compiled_space(g, compilation))
            assert kernel(existing + compiled, vectors, field.q) == actual[g]
            report["exact_compiled_gate_checks"] += 1


def main():
    seed, size = 20261224, 1800
    report = dict.fromkeys((
        "gate_kernel_checks", "nonempty_forced_cores", "feasible_gate_pair_checks",
        "negative_diamond_witnesses", "compiler_failure_witnesses", "exact_compiled_gate_checks",
    ), 0)
    for case in cases(seed, size):
        test_one(case, report)
    print(json.dumps({"seed": seed, "models": size, **report}, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
