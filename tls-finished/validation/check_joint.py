# SPDX-License-Identifier: MIT
"""Independent joint-rate certificate check, using only Python's standard library.

Run from the project root with the Delft link.zip as the sole argument.
For feasibility, keep one server departure bound per decline allowance.
For minimality, visit every positive first rate at one below the fitted
total. Discard downlink intervals by the slope of a violated path.
This checker uses neither the production solver nor a root formula.
"""
import csv
import hashlib
import io
import json
import sys
import zipfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

ARCHIVE = "381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba"
CLOCKS = {
    "sweep": ("160444_fidelity_vs_rate", 10500),
    "tomography": ("172629_full_state_tomography", 4500),
}
POLICIES = (("offer", 0), ("offer", 1), ("offer", 2), ("full", 0))
DEADLINE = 50_000


def load_releases(archive, name):
    stem, size = CLOCKS[name]
    path = f"charlie_data/20210930/20210930_{stem}_client_link_layer_request_timestamps.csv"
    csvfile = io.StringIO(archive.read(path).decode("ascii"))
    raw = [int(row["egp_create"]) for row in csv.DictReader(csvfile)]
    assert len(raw) == size and all(a < b for a, b in zip(raw, raw[1:]))
    return [t - raw[0] for t in raw]


def check_flights():
    expected = Counter()
    for trust, size in (("direct", 10156), ("chain", 15642)):
        expected[trust, "full", 1387, size, 80, 255] = 11
        expected[trust, "resumed", 1658, 1329, 80, 255] = 22
        expected[trust, "declined", 1658, size, 80, 255] = 11
    with open("flights.csv", newline="", encoding="ascii") as text:
        rows = csv.reader(text)
        assert next(rows) == ["trust", "mode", "client_hello", "server_handshake",
                              "client_finished", "server_ticket"]
        assert Counter((t, m, *map(int, sizes)) for t, m, *sizes in rows) == expected


def workload(releases, trust, policy):
    full = {"direct": 10156, "chain": 15642}[trust]
    jobs = []
    expiry = -1
    for t in releases:
        offer = policy == "offer" and t <= expiry
        if not offer:
            expiry = t + 1_000_000
        jobs.append((t, 1658 if offer else 1387, 1329 if offer else full, offer))
    return jobs, full - 1329


def worst(jobs, extra, budget, rates):
    """Exact maximum delay via a budget-indexed tandem dynamic program."""
    u, d, f = rates
    scale = u * d * f
    first = last = peak = 0
    server = [0] * (budget + 1)
    for release, hello, response, offered in jobs:
        first = max(first, release * scale) + 8000 * hello * d * f
        # Descending order keeps the preceding request at k-1 intact.
        for k in range(budget, -1, -1):
            server[k] = max(first, server[k]) + 8000 * response * u * f
            if k and offered:
                decline = max(first, server[k - 1]) + 8000 * (response + extra) * u * f
                server[k] = max(server[k], decline)
        # The final queue adds no uncertain service. Its worst attainable
        # departure is the maximum of separately attainable predecessors.
        last = max(last, server[budget]) + 640000 * u * d
        peak = max(peak, last - release * scale)
    return Fraction(peak, scale)


def inequalities(jobs, extra, budget, cuts):
    """Reconstruct every necessary inequality directly from the trace."""
    rows = []
    for i, p, q, j in cuts:
        assert 0 <= i <= p <= q <= j < len(jobs)
        hello = sum(job[1] for job in jobs[i:p + 1])
        server = sum(job[2] for job in jobs[p:q + 1])
        declines = min(budget, sum(job[3] for job in jobs[p:q + 1]))
        server += declines * extra
        slack = DEADLINE + jobs[j][0] - jobs[i][0]
        rows.append((8000 * hello, 8000 * server, 640000 * (j - q + 1), slack))
    return rows


def violation(row, u, d, f):
    a, b, c, slack = row
    return a * d * f + b * u * f + c * u * d - slack * u * d * f


def rule_out(total, rows):
    """At each u, prove that no integer downlink can satisfy all the cuts."""
    for u in range(1, total - 1):
        lo, hi = 1, total - u - 1
        while lo <= hi:
            d = (lo + hi) // 2
            f = total - u - d
            for row in rows:
                if violation(row, u, d, f) > 0:
                    _, b, c, _ = row
                    # b/d + c/(total-u-d) is convex. Its derivative has
                    # the sign of c*d*d - b*f*f. Discard the nonimproving
                    # half including d, where this row already fails.
                    if c * d * d >= b * f * f:
                        hi = d - 1
                    else:
                        lo = d + 1
                    break
            else:
                raise AssertionError(f"cuts allow smaller split {(u, d, f)}")


def main(path):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ARCHIVE
    with zipfile.ZipFile(path) as archive:
        releases = {k: load_releases(archive, k) for k in CLOCKS}
    check_flights()
    records = json.loads(Path("joint.json").read_text(encoding="utf-8"))
    pending = {(k, t, p, b) for k in CLOCKS for t in ("direct", "chain")
               for p, b in POLICIES}
    for r in records:
        key = r["clock"], r["trust"], r["policy"], r["budget"]
        pending.remove(key)
        k, trust, policy, budget = key
        assert r["deadline_us"] == DEADLINE
        rates = r["rates"]
        assert all(type(x) is int and x > 0 for x in rates)
        assert sum(rates) == r["total"]
        jobs, extra = workload(releases[k], trust, policy)
        assert worst(jobs, extra, budget, rates) == Fraction(r["worst_us"]) <= DEADLINE
        rows = inequalities(jobs, extra, budget, r["cuts"])
        assert all(violation(row, *rates) <= 0 for row in rows)
        rows.sort(key=lambda row: violation(row, *rates), reverse=True)
        rule_out(r["total"] - 1, rows)
        assert len(r["short"])<=4 and all(path in r["cuts"] for path in r["short"])
        rule_out(r["total"] - 1, inequalities(jobs, extra, budget, r["short"]))
        print(*key, rates, r["total"], len(rows), "cuts verified", flush=True)
    assert not pending
    print("All 16 optima verified by independent DP and interval exclusion.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
