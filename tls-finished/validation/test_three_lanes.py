"""Independent exhaustive checks for the three-lane planning certificate."""
# SPDX-License-Identifier: MIT
from fractions import Fraction
from itertools import combinations
from random import Random
from three_lanes import final_bound, measured_ready, minimum_finished_rate


def run_queue(releases, work):
    end = None
    output = []
    for arrival, cost in zip(releases, work, strict=True):
        end = (arrival if end is None else max(end, arrival)) + cost
        output.append(end)
    return output


def outcomes(flags, count):
    offers = [i for i, flag in enumerate(flags) if flag]
    for k in range(min(len(offers), count) + 1):
        yield from map(frozenset, combinations(offers, k))


def run_scenario(release, starts, responses, tail, rates, declines, penalty, prop):
    first_rate, down_rate, final_rate = rates
    a = run_queue(release, (Fraction(8000 * size, first_rate) for size in starts))
    b = run_queue(a, (Fraction(8000 * (size + penalty * (i in declines)), down_rate)
                      for i, size in enumerate(responses)))
    b = [end + prop for end in b]
    c = run_queue(b, (Fraction(8000 * size, final_rate) for size in tail))
    return b, c


def test_scenarios():
    rng = Random(108511)
    count = total_paths = 0
    for _ in range(900):
        n = rng.randint(1, 8)
        release = [rng.randint(-1000, 1000)]
        for _ in range(n - 1):
            release.append(release[-1] + rng.randint(0, 1_000))
        starts = [rng.randint(1, 500) for _ in release]
        responses = [rng.randint(1, 3_000) for _ in release]
        tail = [rng.randint(1, 200) for _ in release]
        offers = [rng.choice([False, True]) for _ in release]
        budget = rng.randrange(n + 3)
        penalty = rng.randint(0, 1_000)
        prop = rng.randint(0, 1_000)
        rates = tuple(rng.randint(100, 5000) for _ in range(3))
        all_paths = [
            run_scenario(release, starts, responses, tail, rates, s, penalty, prop)
            for s in outcomes(offers, budget)
        ]
        total_paths += len(all_paths)
        got = final_bound(release, starts, responses, tail, offers, budget,
                          penalty, *rates, prop)
        expected = max(end - begin for _, c in all_paths
                       for begin, end in zip(release, c, strict=True))
        assert Fraction(got.delay_numerator, got.scale) == expected
        assert got.first <= got.response_start <= got.finished_start <= got.last
        assert len(got.declines) <= budget
        assert all(offers[i] and got.response_start <= i <= got.finished_start
                   for i in got.declines)
        _, witnessed = run_scenario(release, starts, responses, tail, rates,
                                    frozenset(got.declines), penalty, prop)
        assert witnessed[got.last] - release[got.last] == expected
        ready, scale = measured_ready(release, starts, responses, offers, budget,
                                     penalty, *rates[:2], prop)
        ready = [v.time for v in ready]
        assert [Fraction(x, scale) for x in ready] == [
            max(b[i] for b, _ in all_paths) for i in range(n)
        ]
        delay = rng.randint(1_000, 140_000)
        deadlines = [(r + delay) * scale for r in release]
        reservation = minimum_finished_rate(ready, deadlines, tail, scale)
        if any(d <= r for r, d in zip(ready, deadlines, strict=True)):
            assert reservation is None
        else:
            candidates = [
               Fraction(8000 * scale * sum(tail[i:j + 1]), deadlines[j] - ready[i])
               for j in range(n) for i in range(j + 1)
            ]
            exact = max(candidates)
            assert reservation.rate == -(-exact.numerator // exact.denominator)
            i, j = reservation.first, reservation.last
            assert Fraction(8000 * scale * sum(tail[i:j + 1]), deadlines[j] - ready[i]) == exact
            a = final_bound(release, starts, responses, tail, offers, budget, penalty,
                            *rates[:2], reservation.rate, prop)
            assert a.delay_numerator <= delay * a.scale
            if reservation.rate > 1:
                b = final_bound(release, starts, responses, tail, offers, budget, penalty,
                                *rates[:2], reservation.rate - 1, prop)
                assert b.delay_numerator > delay * b.scale
        count += 1
    print(f"{count} independent seeded workloads, {total_paths} enumerated decline scenarios")


def test_tangents():
    rng = Random(4555)
    for _ in range(1800):
        n = rng.randrange(1, 45)
        ready = [-5000]
        for i in range(n - 1):
            ready.append(ready[-1] + rng.randrange(1, 400))
        count = [rng.randrange(1, 5000) for _ in ready]
        # Deadline variation need not be ordered or constant.
        deadlines = [a + rng.randrange(1, 6000) for a in ready]
        scale = rng.randrange(1, 20)
        reserved = minimum_finished_rate(ready, deadlines, count, scale)
        expected = max(
            Fraction(8000 * scale * sum(count[i:j + 1]), deadlines[j] - ready[i])
            for j in range(n) for i in range(j + 1)
        )
        assert reserved.rate == -(-expected.numerator // expected.denominator)
    print("1800 lower-hull reservations checked against all interval slopes")


if __name__ == "__main__":
    test_scenarios()
    test_tangents()
