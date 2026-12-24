# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exhaustive-model checker using explicit F2 span sets."""

from itertools import combinations, product
import json
from random import Random


def span(rows):
    result = {0}
    for row in rows:
        result |= {existing ^ row for existing in result}
    return frozenset(result)


def rank(subspace):
    return len(subspace).bit_length() - 1


def dot(first, second):
    return (first & second).bit_count() % 2


def ancestors(size, edges):
    downsets = [1 << event for event in range(size)]
    for event, predecessor in sorted(edges):
        downsets[event] |= downsets[predecessor]
    return downsets


def check(size, edges, dimension, existing, rows, totals, check_optima=False):
    full = (1 << size) - 1
    downsets = ancestors(size, edges)
    ideals = [gate for gate in range(full + 1)
              if all(not (gate & (1 << event)) or need & gate == need
                     for event, need in enumerate(downsets))]
    # This oracle is derived solely from the ideals, independently of
    # transitive upward-closure computations.
    maximal_avoider = {
        exit_set: max(gate for gate in ideals if not gate & exit_set)
        for exit_set in range(full + 1)
    }
    spaces = {
        gate: span(existing + tuple(vector for exits, vectors in rows
                                    if not (gate & exits) for vector in vectors))
        for gate in ideals
    }
    baseline_rank = rank(span(existing))
    deficits = {gate: rank(space) - baseline_rank for gate, space in spaces.items()}
    compiled_spaces = {
        gate: span(tuple(spaces[full]) + tuple(
            vector
            for event in range(size)
            if not (gate & (1 << event))
            for vector in spaces[maximal_avoider[1 << event]]
        ))
        for gate in ideals
    }
    for gate in ideals:
        assert compiled_spaces[gate] <= spaces[gate]
        totals["gate_span_checks"] += 1
        # Independent dimension check by explicitly listing the space of
        # coefficient vectors that pass all pending and prior equations.
        kernel_size = sum(all(not dot(vector, coeff) for vector in spaces[gate])
                          for coeff in range(1 << dimension))
        assert kernel_size == 1 << (dimension - baseline_rank - deficits[gate])
        totals["annihilator_checks"] += 1
    compiler_passes = all(
        set(vectors) <= compiled_spaces[maximal_avoider[exits]]
        for exits, vectors in rows
    )
    assert compiler_passes == (spaces == compiled_spaces)
    if not compiler_passes:
        failure = next((exits, vector) for exits, vectors in rows for vector in vectors
                       if vector not in compiled_spaces[maximal_avoider[exits]])
        exit_set, missing = failure
        rejecting_gate = maximal_avoider[exit_set]
        assert rejecting_gate in ideals and not rejecting_gate & exit_set
        assert missing in spaces[rejecting_gate]
        assert any(dot(missing, coeff)
                   and all(not dot(row, coeff) for row in compiled_spaces[rejecting_gate])
                   for coeff in range(1 << dimension))
        totals["compiler_witness_checks"] += 1
    totals["compiler_exact_models"] += int(compiler_passes)
    totals["models"] += 1

    meets_preserved = True
    globally_submodular = True
    for left, right in combinations(ideals, 2):
        total_space = span(tuple(spaces[left]) + tuple(spaces[right]))
        meet_space = spaces[left & right]
        join_space = spaces[left | right]
        intersection = spaces[left] & spaces[right]
        assert join_space <= intersection and total_space <= meet_space
        overlap = rank(intersection) - rank(join_space)
        interaction = rank(meet_space) - rank(total_space)
        slack = (deficits[left] + deficits[right]
                 - deficits[left | right] - deficits[left & right])
        assert slack == overlap - interaction
        globally_submodular &= slack >= 0
        meets_preserved &= total_space == meet_space
        totals["pair_rank_checks"] += 1
    assert meets_preserved == compiler_passes

    diamonds_pass = True
    for base in ideals:
        available = [1 << event for event in range(size)
                     if not base & (1 << event) and (base | (1 << event)) in ideals]
        for event_a, event_b in combinations(available, 2):
            groups = {mask: [] for mask in (0, event_a, event_b, event_a | event_b)}
            for exits, vectors in rows:
                if not base & exits:
                    groups[exits & (event_a | event_b)].extend(vectors)
            none, only_a, only_b, both = (groups[key] for key in
                                         (0, event_a, event_b, event_a | event_b))
            bottom = span(existing + tuple(none))
            survivor_a = span(tuple(bottom) + tuple(only_b))
            survivor_b = span(tuple(bottom) + tuple(only_a))
            without_both = span(tuple(survivor_a) + tuple(survivor_b))
            before = span(tuple(without_both) + tuple(both))
            assert survivor_a == spaces[base | event_a]
            assert survivor_b == spaces[base | event_b]
            assert bottom == spaces[base | event_a | event_b]
            assert before == spaces[base]
            overlap = rank(survivor_a & survivor_b) - rank(bottom)
            interaction = rank(before) - rank(without_both)
            diamonds_pass &= overlap >= interaction
            totals["diamond_checks"] += 1
    assert diamonds_pass == globally_submodular
    totals["submodular_models"] += int(globally_submodular)
    totals["submodular_uncompilable_models"] += int(globally_submodular and not compiler_passes)

    if check_optima and globally_submodular:
        for costs in product((-1, 0, 2), repeat=size):
            price = {gate: sum(cost for idx, cost in enumerate(costs)
                               if gate & (1 << idx)) for gate in ideals}
            previous_least = previous_greatest = 0
            for multiplier in (0, 1, 2, 5):
                value = min(price[gate] + multiplier * deficits[gate] for gate in ideals)
                optimizers = [gate for gate in ideals
                              if price[gate] + multiplier * deficits[gate] == value]
                least, greatest = full, 0
                for gate in optimizers:
                    least &= gate
                    greatest |= gate
                assert least in optimizers and greatest in optimizers
                assert least & previous_least == previous_least
                assert greatest & previous_greatest == previous_greatest
                previous_least, previous_greatest = least, greatest
                totals["nested_optimum_checks"] += 1
    return compiler_passes, globally_submodular


def main():
    totals = dict.fromkeys(("models", "gate_span_checks", "annihilator_checks",
                            "compiler_witness_checks", "compiler_exact_models",
                            "pair_rank_checks", "diamond_checks", "submodular_models",
                            "submodular_uncompilable_models", "nested_optimum_checks"), 0)
    possible_edges = [(larger, smaller) for larger in range(3) for smaller in range(larger)]
    choices = [(exits, (direction,)) for exits in range(8) for direction in range(4)]
    for edge_bits in product((False, True), repeat=len(possible_edges)):
        edges = [edge for edge, present in zip(possible_edges, edge_bits) if present]
        for existing_direction, rows in product(range(4), combinations(choices, 2)):
            check(3, edges, 2, (existing_direction,), rows, totals)

    rng = Random(20261224)
    for _ in range(128):
        size, dimension = rng.randrange(1, 6), rng.randrange(1, 6)
        edges = [(larger, smaller) for larger in range(size) for smaller in range(larger)
                 if rng.random() < 0.35]
        existing = tuple(rng.randrange(1 << dimension) for _ in range(rng.randrange(3)))
        rows = tuple((rng.randrange(1 << size),
                      tuple(rng.randrange(1 << dimension) for _ in range(rng.randrange(1, 4))))
                     for _ in range(4))
        check(size, edges, dimension, existing, rows, totals, check_optima=True)

    # Exact compensation: both separately pending singleton rows share a
    # direction, while the multi-exit row spans an independent direction.
    assert check(2, [], 2, (), ((1, (1,)), (2, (1,)), (3, (2,))),
                 totals, check_optima=True) == (False, True)
    assert check(2, [], 2, (), ((3, (2,)),), totals) == (False, False)
    assert check(2, [], 2, (), ((1, (1,)), (2, (2,)), (3, (3,))),
                 totals) == (True, True)
    # The quotient deficit is one, but neither permissible individual
    # measurement suffices. The allowed pair suffices.
    assert not span((1,)) <= span((2,))
    assert not span((1,)) <= span((3,))
    assert span((1,)) <= span((2, 3))
    print(json.dumps(totals, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
