"""Tiny-instance checks for interval cores augmented by nested support chains."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import combinations, permutations
from math import ceil
from random import Random

from scipy.optimize import linprog


def powerset(n):
    for size in range(n + 1):
        for items in combinations(range(n), size):
            yield set(items)


def operationally_feasible(prepared, count):
    # Alternative outages. Every release is zero and every setup delay is one.
    # Slots are precisely the nonzero units of the corresponding scenario.
    for start in range(0, 3 * count, 3):
        deadlines = [2, 3, 2]
        for jobs, slots in [((0, 1), (0, 1)), ((1, 2), (0, 1)), ((0, 1, 2), (0, 1, 2))]:
            if not any(all(int(start + job not in prepared) <= slot < deadlines[job]
                           for job, slot in zip(jobs, assignment))
                       for assignment in permutations(slots)):
                return False
    return True


def verify_star(m):
    """Compare every positive Hall row and LP against the claimed star system."""
    deadlines = [2] + [m + 2 - i for i in range(1, m + 1)]
    calendars = [(range(1, m + 1), [m - 1, 1] + [0] * (m - 1))]
    for i in range(1, m + 1):
        calendar = [int(t < 2 or t >= deadlines[i]) for t in range(m + 1)]
        calendars.append((range(i + 1), calendar))
    rows = []
    for cohort, calendar in calendars:
        for last in range(1, m + 2):
            support = {j for j in cohort if deadlines[j] <= last}
            assert len(support) <= sum(calendar[:last])
            quota = len(support) - sum(calendar[1:last])
            if quota > 0:
                rows.append((support, quota))
                core = sorted(support - {0})
                assert core == list(range(core[0], core[-1] + 1))
    lp = linprog([1] * (m + 1), [[-int(i in s) for i in range(m + 1)] for s, q in rows],
                 [-q for s, q in rows], bounds=(0, 1), method="highs")
    assert lp.success and abs(lp.fun - (m - 1 + 1 / m)) < 1e-7
    if m <= 9:
        for p in powerset(m + 1):
            star = len(p - {0}) >= m - 1 and (0 in p or len(p) == m)
            assert all(len(p & s) >= q for s, q in rows) == star
            ok = True
            for cohort, calendar in calendars:
                remaining = set(cohort)
                for slot, cap in enumerate(calendar):
                    candidates = remaining if slot else remaining & p
                    for item in sorted(candidates, key=deadlines.__getitem__)[:cap]:
                        ok &= slot < deadlines[item]
                        remaining.remove(item)
                ok &= not remaining
            assert ok == star


def verify(seed=4837):
    for m in [*range(2, 10), 16, 32, 64]:
        verify_star(m)
    # Each triangle has a two-position interval core and one singleton exception.
    # The second triangle uses an independent exceptional chain.
    for count in (1, 2):
        m = 3 * count
        edges = [set(pair) for start in range(0, m, 3)
                 for pair in combinations(range(start, start + 3), 2)]
        assert all(operationally_feasible(p, count) == all(p & e for e in edges)
                   for p in powerset(m))
        ip = next(len(p) for p in powerset(m) if all(p & e for e in edges))
        lp = linprog([1] * m, [[-int(i in e) for i in range(m)] for e in edges],
                     [-1] * m, bounds=(0, 1), method="highs")
        assert lp.success and abs(lp.fun - 1.5 * count) < 1e-7 and ip == 2 * count
        assert (ip == ceil(lp.fun)) == (count == 1)
    rng = Random(seed)
    tested = 0
    fractional = 0
    for _ in range(600):
        core = rng.randrange(1, 5)
        chains = [rng.randrange(1, 4) for _ in range(rng.choice([1, 1, 2]))]
        n = core + sum(chains)
        rows = []
        for j in range(rng.randrange(2, 11)):
            lo, hi = sorted(rng.sample(range(core + 1), 2))
            support = set(range(lo, hi))
            pos = core
            for width in chains:
                support.update(range(pos, pos + rng.randrange(width + 1)))
                pos += width
            rows.append((support, rng.randrange(1, len(support) + 1)))
        optimum = next(len(p) for p in powerset(n)
                       if all(len(p & support) >= q for support, q in rows))
        relaxation = linprog([1] * n, [[-int(i in s) for i in range(n)] for s, q in rows],
                             [-q for s, q in rows], bounds=(0, 1), method="highs")
        assert relaxation.success
        assert optimum - relaxation.fun < len(chains) - 1e-7
        if optimum - relaxation.fun > 1e-7:
            fractional += 1
        if len(chains) == 1:
            assert optimum == ceil(relaxation.fun - 1e-7)
            values = []
            for t in range(chains[0] + 1):
                exceptions = set(range(core, core + t))
                score = next((len(p) + t for p in powerset(core)
                              if all(len((p | exceptions) & s) >= q for s, q in rows)), None)
                if score is not None:
                    values.append(score)
            assert min(values) == optimum
            assert all(a + c >= 2 * b for a, b, c in zip(values, values[1:], values[2:]))
        tested += 1
    print(f"{tested} checks passed, including {fractional} with a strict LP gap")


if __name__ == "__main__":
    verify()
