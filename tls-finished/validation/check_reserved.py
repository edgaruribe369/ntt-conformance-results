"""Independently check a three-reservation implementation and field claims."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from random import Random
import csv
import hashlib
import io
import json
import sys
from zipfile import ZipFile

from three_lanes import final_bound, robust_ready


def normalized(bound):
    return Fraction(bound.delay_numerator, bound.scale)


def compare_random(study):
    rng = Random(36355)
    checked = 0
    for i in range(750):
        n = rng.randint(1, 8)
        release = sorted(rng.randrange(-300, 3000) for _ in range(n))
        hello = [rng.randint(1, 1000) for _ in release]
        server = [rng.randint(1, 4000) for _ in release]
        finish = [rng.randint(1, 200) for _ in release]
        flags = [bool(rng.getrandbits(1)) for _ in release]
        budget = rng.randint(0, n + 1)
        penalty = rng.randint(0, 3000)
        transit = rng.randrange(500)
        model = study.Pipeline(release, hello, server, finish, flags, penalty, transit)
        u, d, f = (rng.randint(1, 10_000) for _ in range(3))
        reference = lambda first, down, last: final_bound(
            release, hello, server, finish, flags, budget, penalty, first, down, last, transit
        )
        now = model.worst(u, d, f, budget, witness=True)
        expected = reference(u, d, f)
        assert Fraction(now.lag, now.scale) == normalized(expected)
        assert now.start <= now.first_pivot <= now.second_pivot <= now.end
        assert len(now.declines) <= budget and all(
            flags[k] and now.first_pivot <= k <= now.second_pivot for k in now.declines
        )
        a, b, c, j = now.start, now.first_pivot, now.second_pivot, now.end
        reconstructed = (release[a] - release[j] + transit
                         + Fraction(8000 * sum(hello[a:b + 1]), u)
                         + Fraction(8000 * (sum(server[b:c + 1]) + len(now.declines) * penalty), d)
                         + Fraction(8000 * sum(finish[c:j + 1]), f))
        assert reconstructed == normalized(expected)
        total = rng.randrange(2, 65)
        x, y, optimum = study.best_uplink(model, total, d, budget)
        assert x + y == total
        assert Fraction(optimum.lag, optimum.scale) == min(
            normalized(reference(k, d, total - k)) for k in range(1, total)
        )
        checked += 1

        if i < 180:
            limit = rng.randrange(700_000, 7_000_000)
            rates = study.minimum_uplink(model, d, budget, limit)
            arrivals = robust_ready(
                [r * d for r in release], [0] * n,
                [8000 * s for s in server], flags, budget, 8000 * penalty,
            )
            down_lag = max(t.time - r * d for t, r in zip(arrivals, release, strict=True)) + transit * d
            if down_lag >= limit * d:
                assert rates is None
                continue
            assert rates is not None
            first, last, bound = rates
            assert normalized(reference(first, d, last)) <= limit
            previous = first + last - 1
            if previous >= 2:
                assert min(normalized(reference(k, d, previous - k))
                           for k in range(1, previous)) > limit
    print(f"{checked} random flight witnesses and all fixed-sum splits agreed")


CLOCKS = {
    "sweep": ("160444_fidelity_vs_rate", 10500,
              "6511b40d9505fc371e700aeae0932eb1f27b2989514a2889b59347f5d4e7ed32"),
    "tomography": ("172629_full_state_tomography", 4500,
                    "6973f8d5bc3d5a44689966450767508148ec3a2562f20bfb6724b58dbe028df1"),
}


def read_clock(archive, mode):
    stem, n, digest = CLOCKS[mode]
    with ZipFile(archive) as source:
        csv_bytes = source.read(f"charlie_data/20210930/20210930_{stem}_client_link_layer_request_timestamps.csv")
    assert hashlib.sha256(csv_bytes).hexdigest() == digest
    t = [int(row["egp_create"]) for row in csv.DictReader(io.StringIO(csv_bytes.decode("ascii")))]
    assert len(t) == n and all(a < b for a, b in zip(t, t[1:]))
    return [x - t[0] for x in t]


def read_profiles(table):
    data = {}
    with table.open(newline="") as text:
        for row in csv.DictReader(text):
            key = (row["trust"], row["mode"])
            values = tuple(int(row[k]) for k in ("client_hello", "server_handshake", "client_finished"))
            assert key not in data or data[key] == values
            data[key] = values
    return data


def best_reference(total, d, value):
    lo, hi = 1, total - 1
    cache = {}

    def score(up):
        if up not in cache:
            cache[up] = normalized(value(up, d, total - up))
        return cache[up]

    while lo < hi:
        mid = (lo + hi) // 2
        if score(mid) <= score(mid + 1):
            hi = mid
        else:
            lo = mid + 1
    return score(lo)


def compare_field(directory, archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba"
    )
    profiles = read_profiles(directory / "flights.csv")
    feasible = unbounded = 0
    for clock in CLOCKS:
        release = read_clock(archive, clock)
        for trust in ("direct", "chain"):
            data = json.loads((directory / f"{clock}-{trust}.json").read_text())
            assert data["requests"] == len(release)
            full, resumed, decline = [profiles[trust, k] for k in ("full", "resumed", "declined")]
            extra = decline[1] - resumed[1]
            last = -1_000_001
            bitmap = []
            for r in release:
                offer = r - last <= 1_000_000
                bitmap.append(offer)
                if not offer:
                    last = r
            for case in data["cases"]:
                flags = bitmap if case["policy"] == "offer" else [False] * len(release)
                budget, d, deadline = case["budget"], case["downlink"], data["deadline_us"]
                a, b, c = zip(*(resumed if x else full for x in flags), strict=True)
                arrivals = robust_ready(
                    [r * d for r in release], [0] * len(release),
                    [8000 * s for s in b], flags, budget, 8000 * extra,
                )
                bound = max(t.time - r * d for t, r in zip(arrivals, release, strict=True))
                if "total_up" not in case:
                    assert bound >= deadline * d
                    unbounded += 1
                    continue
                assert bound < deadline * d
                u, f = case["first"], case["finish"]
                total = case["total_up"]
                assert total == u + f

                def value(first, down, tail):
                    return final_bound(release, a, b, c, flags, budget, extra, first, down, tail)

                expected = normalized(value(u, d, f))
                saved = case["witness"]
                assert Fraction(saved["lag"], saved["scale"]) == expected <= deadline
                if total > 2:
                    assert best_reference(total - 1, d, value) > deadline
                feasible += 1
            print(f"{clock} {trust}: independent readiness and allocation checks passed", flush=True)
    print(f"{feasible} exact finite minima and {unbounded} infeasible fixed downlink cases")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.study.resolve()))
    import reserved
    compare_random(reserved)
    if args.archive is not None:
        compare_field(args.study, args.archive)


if __name__ == "__main__":
    main()
