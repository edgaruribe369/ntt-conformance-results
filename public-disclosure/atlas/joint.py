# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run python3 joint.py > joint-results.json with the standard library.

One synthetic four-cycle proof, fresh independent layout and prover coins.
The observer sees (center, tier, labeled graph, challenge, response). The
three-bit request x is the lexicographic index of a graph isomorphism.
The deterministic verifier chooses its bit after seeing metadata and graph.

For each metadata value m, a challenge rule restricts to one of 8 functions
on the 3 graphs. Since m is part of the transcript, the full L1 distance
sums over disjoint blocks. Exhausting all 8 local choices independently in
every block covers all 8**16 rules by factorization. We also build whole
histograms explicitly for rules with and without metadata dependence.
Only final public transcripts count. The simulator's internal retries, time
and any implementation side effects are outside this experiment.
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import permutations, product


def require(value, detail):
    if not value:
        raise AssertionError(detail)


# A four-cycle on these vertices is uniquely specified by its two missing
# edges. Its message ID is the vertex opposite vertex zero, numbered 1..3.
PERMS = tuple(permutations(range(4)))
PAIR = (((0, 2), (1, 3)), ((0, 1), (2, 3)))
META = tuple(product(range(8), (0, 2)))
RULES = range(8)


def graph(which, perm):
    for a, b in PAIR[which]:
        if perm[a] == 0:
            return perm[b]
        if perm[b] == 0:
            return perm[a]
    raise AssertionError("permutation omitted vertex zero")


def bit(rule, message):
    return (rule >> (message - 1)) & 1


def honest(m, witness, rule):
    hist = Counter()
    for shuffle in PERMS:
        message = graph(0, shuffle)
        challenge = bit(rule, message)
        response = shuffle
        if challenge:
            # Solve response[witness[v]] = shuffle[v] for all four v.
            tmp = [None] * 4
            for v, image in enumerate(witness):
                tmp[image] = shuffle[v]
            response = tuple(tmp)
        require(graph(challenge, response) == message, "inconsistent response")
        hist[m, message, challenge, response] += 1
    return hist


def simulate(m, rule):
    # Independent uniform guesses, conditioned on agreement with the verifier.
    hist = Counter()
    for challenge, response in product((0, 1), PERMS):
        message = graph(challenge, response)
        if bit(rule, message) == challenge:
            hist[m, message, challenge, response] += 1
    require(hist.total() == 24, "conditional simulator normalizer")
    return hist


def check():
    witnesses = [p for p in PERMS if graph(0, p) == graph(1, PERMS[0])]
    require(len(witnesses) == 8 and {graph(0, p) for p in PERMS} == {1, 2, 3},
            "graph orbit")
    support = [{(x, 0)} | {(j, 2) for j in range(8) if (x ^ j).bit_count() <= 2}
               for x in range(8)]
    public = {(j, 2) for j in range(8)}
    # A simulator with arbitrary metadata distribution Q has average overlap
    # at most sum_m Q(m) * fraction of real supports containing m <= 7/8.
    freq = [sum(m in row for row in support) for m in META]
    radius_lower_bound = 1 - Fraction(max(freq), len(witnesses))
    require(radius_lower_bound == Fraction(1, 8), "support lower bound")
    denominator = 8 * len(PERMS)
    conditional = active = common = flat = adaptive = 0
    for x, w in enumerate(witnesses):
        row = support[x]
        require(len(row) == 8 and len(row & public) == 7, "metadata supports")
        require(Fraction(sum(t for j, t in row), len(row)) == Fraction(7, 4), "cost")
        blocks = {}
        total_l1 = 0
        for m in META:
            local = set()
            for rule in RULES:
                p, q = honest(m, w, rule), simulate(m, rule)
                require(p == q, "conditional view mismatch")
                conditional += 1
                active += int(m in row or m in public)
                common += int(m in row and m in public)
                a = p if m in row else Counter()
                b = q if m in public else Counter()
                blocks[m, rule] = a, b
                local.add((a - b).total() + (b - a).total())
            require(local == {24 * int((m in row) != (m in public))}, "local L1")
            total_l1 += local.pop()
        require(Fraction(total_l1, 2 * denominator) == radius_lower_bound, "joint TV")

        # Full histograms for 8 metadata-independent rules and 8 rules
        # depending on both center and tier. No witness enters the rule.
        for dependent, seed in product((False, True), RULES):
            real, simulated = Counter(), Counter()
            for m in META:
                j, t = m
                rule = seed ^ j ^ t if dependent else seed
                a, b = blocks[m, rule]
                real.update(a)
                simulated.update(b)
            require(real.total() == simulated.total() == denominator, "joint mass")
            overlap = (real & simulated).total()
            require(overlap == 168 and 1 - Fraction(overlap, denominator) == radius_lower_bound,
                    "complete histogram TV")
            if dependent:
                adaptive += 1
            else:
                flat += 1
    return {
        "scope": "One synthetic public transcript with independent coins. Metadata includes center and tier.",
        "witnesses": len(witnesses), "metadata_values": len(META), "graphs": 3,
        "local_challenge_maps": len(RULES),
        "metadata_dependent_rule_space_by_factorization": len(RULES)**len(META),
        "conditional_histogram_matches_including_zero_weight_blocks": conditional,
        "active_block_checks": active, "shared_support_block_checks": common,
        "explicit_full_histogram_pairs": {"metadata_independent": flat, "metadata_dependent": adaptive},
        "mass_units_per_histogram": denominator, "overlap_units": overlap,
        "metadata_tv": "1/8", "conditional_proof_tv": "0", "joint_tv": str(radius_lower_bound),
        "optimal_worst_case_tv_for_this_encoder": str(radius_lower_bound),
        "real_expected_variable_tier_cost": "7/4"
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
