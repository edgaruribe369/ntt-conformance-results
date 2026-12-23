# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check the span-strengthened relaxation against all candidate subsets.

Run python3 -B mixed_check.py in the solver folder, or append the path
containing envelope.py. Only the solver requires NumPy. No network I/O.
"""
from itertools import accumulate, combinations, product
import json
import sys

if __name__ == "__main__" and len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
import envelope


def fits(t, seq, quota, width):
    # A violating half-open interval still violates after moving its
    # left endpoint to the first selected time that it contains.
    return all(sum(t[i] <= t[j] < t[i] + width for j in seq) <= quota
               for i in seq)


def triple(seq):
    return seq[0], seq[-1], len(seq)


def continuous_span(r, gap, k, width):
    # Independently evaluate all possible chains of single-gap and
    # k-step constraints. A chain of r-1 index steps uses z long jumps
    # and r-1-z*k single jumps, for some z from 0 to floor((r-1)/k).
    via_paths = max(z * width + (r - 1 - z * k) * gap
                    for z in range(1 + (r - 1) // k))
    blocks, rem = divmod(r - 1, k)
    if via_paths != blocks * max(width, k * gap) + rem * gap:
        raise ArithmeticError("span formula")
    return via_paths


def check_case(t, args, profiles):
    base, gap, k, width = args
    short, long, joint = set(), set(), set()
    for r in range(2, len(t) + 1):
        for seq in combinations(range(len(t)), r):
            first = fits(t, seq, 1, gap)
            second = fits(t, seq, 1, base) and fits(t, seq, k, width)
            key = triple(seq)
            if first:
                short.add(key)
            if second:
                long.add(key)
            if first and second:
                joint.add(key)
    paired = short & long
    mixed = {(i, j, r) for i, j, r in paired
             if t[j] - t[i] >= continuous_span(r, gap, k, width)}
    if not joint <= mixed <= paired:
        raise ArithmeticError((t, args, joint - mixed))
    answers = []
    for a, v, price, single in profiles:
        def score(key):
            i, j, r = key
            return a[i] + v[j] + (r - 2) * price

        def optimum(keys):
            return max([single] + [score(key) for key in keys])

        target = optimum(mixed)
        actual, x, y = envelope.pair_bounds(
            t, a, v, price, single, *args, continuous=True)
        if actual != target:
            raise ArithmeticError((t, args, a, v, price, single, target, actual))
        if actual == single:
            if x or y:
                raise ArithmeticError("unexpected witness at floor")
        else:
            for seq in (x, y):
                if len(seq) < 2 or seq != sorted(set(seq)) or not 0 <= seq[0] < seq[-1] < len(t):
                    raise ArithmeticError(("invalid indices", seq))
            key = triple(x)
            if (key != triple(y) or key not in mixed or score(key) != actual
                    or not fits(t, x, 1, gap) or not fits(t, y, 1, base)
                    or not fits(t, y, k, width)):
                raise ArithmeticError(("invalid mixed witness", t, args, x, y))
        answers.append((optimum(joint), target, optimum(paired)))
    return answers, (len(joint), len(mixed), len(paired))


def blocks(m):
    # Each block has five eligible rows and a -3 credit at 12*b+8.
    # The prefix before all five rows equals -3*b. Between first and last
    # selected rows there are exactly last_block-first_block such credits.
    t = [12*b + x for b in range(m) for x in (0, 1, 3, 5, 7)]
    a = [1 + 3*(i // 5) for i in range(len(t))]
    v = [1 - 3*(i // 5) for i in range(len(t))]
    profile = a, v, 1, 1
    args = 1, 2, 2, 5
    exact = envelope.solve(t, *profile, [(1, 2), (2, 5)])[0]
    relaxed, x, y = envelope.pair_bounds(t, *profile, *args, continuous=True)
    # Explicit concatenated witnesses use times 0,3,5,7 and 0,1,5,7 per
    # block. Total span 12*m-5 exceeds the rank-4*m lower bound by 2*m-2.
    p = [5*b+i for b in range(m) for i in (0, 2, 3, 4)]
    q = [5*b+i for b in range(m) for i in (0, 1, 3, 4)]
    span = continuous_span(4*m, 2, 2, 5)
    if (exact, relaxed, t[-1] - t[0] - span) != (3, m+3, 2*m-2):
        raise ArithmeticError((m, exact, relaxed, span))
    for short, long in ((p, q), (x, y)):
        if (triple(short) != triple(long) or triple(short) != (0, 5*m-1, 4*m)
                or not fits(t, short, 1, 2) or not fits(t, long, 1, 1)
                or not fits(t, long, 2, 5)):
            raise ArithmeticError(("block witness", m, short, long))
    if m <= 2:
        answers, _ = check_case(t, args, [profile])
        if answers != [(3, m+3, m+3)]:
            raise ArithmeticError(("exhaustive block check", m, answers))
    return dict(blocks=m, joint=exact, mixed=relaxed, span_slack=2*m-2)


def main():
    out = dict(grids=0, subsets_size_at_least_two=0, score_profiles=0,
               joint_triples=0, mixed_triples=0, paired_triples=0,
               strict_mixed_improvements=0, strict_joint_improvements=0)
    for n in range(7):
        profiles = [([1]*n, [1]*n, 1, 1),
                    ([(7*i+2) % 11-5 for i in range(n)],
                     [(5*i+6) % 9-4 for i in range(n)], 3, -2)]
        for steps in product((1, 2, 3), repeat=max(0, n-1)):
            t = list(accumulate((-4,) + steps)) if n else []
            for (base, gap), k, width in product(
                    [(0, 0), (1, 2), (0, 3), (2, 2)], (1, 2, 3, 5), (0, 4, 5, 7, 8)):
                answers, sizes = check_case(t, (base, gap, k, width), profiles)
                out["grids"] += 1
                out["subsets_size_at_least_two"] += 2**n - n - 1
                out["joint_triples"] += sizes[0]
                out["mixed_triples"] += sizes[1]
                out["paired_triples"] += sizes[2]
                for exact, mixed, paired in answers:
                    out["score_profiles"] += 1
                    out["strict_mixed_improvements"] += int(mixed < paired)
                    out["strict_joint_improvements"] += int(exact < mixed)
    # A short/long witness pair exists at rank four, but span 6 < 7.
    t = [0, 1, 2, 4, 5, 6]
    answers, _ = check_case(t, (1, 2, 2, 5), [([1]*6, [1]*6, 1, 1)])
    if answers != [(3, 3, 4)]:
        raise ArithmeticError(("strict improvement", answers))
    out["strict_example_joint_mixed_paired"] = answers[0]
    out["block_family"] = [blocks(m) for m in (1, 2, 4, 8, 16, 32, 64)]
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
