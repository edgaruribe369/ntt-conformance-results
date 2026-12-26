"""Exact three-lane FIFO deadline calculations for TLS flight sizes."""
# SPDX-License-Identifier: MIT
from collections import deque
from dataclasses import dataclass
from itertools import islice

UNITS = 8000  # At one kbit/s, a byte takes 8,000 microseconds.


@dataclass(frozen=True)
class Ready:
    time: int
    first: int
    response_start: int


@dataclass(frozen=True)
class Bound:
    delay_numerator: int
    scale: int
    first: int
    response_start: int
    finished_start: int
    last: int
    declines: tuple[int, ...]


@dataclass(frozen=True)
class TailReservation:
    rate: int
    first: int
    last: int


def robust_ready(releases, starts, responses, offers, budget, penalty):
    """Return sharp absolute server-flight times in the supplied units.

    Caller supplies equal-length arrays with nondecreasing releases, positive
    service, and nonnegative decline budget and service penalty.
    """
    upstream_end = None
    upstream_first = 0
    response_prefix = 0
    offer_prefix = 0
    saturated_end = 0
    records = []
    unsaturated = deque()
    saturated = None
    arrivals = []
    for job, (release, hello, server, offered) in enumerate(
        zip(releases, starts, responses, offers, strict=True)
    ):
        if upstream_end is None or upstream_end <= release:
            upstream_end, upstream_first = release, job
        upstream_end += hello
        offset = upstream_end - response_prefix
        records.append((offer_prefix, offset, upstream_first))

        key = offset - penalty * offer_prefix
        while unsaturated and unsaturated[-1][0] <= key:
            unsaturated.pop()
        unsaturated.append((key, job))
        response_prefix += server
        offer_prefix += int(offered)

        cutoff = offer_prefix - budget
        while saturated_end <= job and records[saturated_end][0] <= cutoff:
            value = records[saturated_end][1]
            if saturated is None or value > saturated[0]:
                saturated = (value, saturated_end)
            saturated_end += 1
        while unsaturated and unsaturated[0][1] < saturated_end:
            unsaturated.popleft()
        best = None
        if saturated is not None:
            best = (saturated[0] + penalty * budget, saturated[1])
        if unsaturated:
            candidate = (unsaturated[0][0] + penalty * offer_prefix, unsaturated[0][1])
            if best is None or candidate > best:
                best = candidate
        assert best is not None
        score, pivot = best
        arrivals.append(Ready(score + response_prefix, records[pivot][2], pivot))
    return arrivals


def measured_ready(releases, hello_bytes, response_bytes, offers, budget,
                   extra_bytes, first_rate, down_rate, total_propagation=0):
    """Return robust server-flight arrival bounds plus all constant transit.

    Adding final one-way transit here shifts the entire Finished lane. This
    yields true final-receipt times after serialization, under constant transit.
    """
    if min(first_rate, down_rate) <= 0 or min(budget, extra_bytes, total_propagation) < 0:
        raise ValueError("rates must be positive and budget, penalty, and transit nonnegative")
    scale = first_rate * down_rate
    observations = robust_ready(
        [r * scale for r in releases],
        [UNITS * n * down_rate for n in hello_bytes],
        [UNITS * n * first_rate for n in response_bytes],
        offers, budget, UNITS * extra_bytes * first_rate,
    )
    transit = total_propagation * scale
    return [Ready(r.time + transit, r.first, r.response_start) for r in observations], scale


def final_bound(releases, hello_bytes, response_bytes, finished_bytes, offers,
                budget, extra_bytes, first_rate, down_rate, finished_rate,
                total_propagation=0):
    """Sharp maximum release-to-server-receipt lag for reserved logical lanes."""
    if finished_rate <= 0 or any(x <= 0 for x in finished_bytes):
        raise ValueError("Finished bytes and rate must be positive")
    ready, first_scale = measured_ready(
        releases, hello_bytes, response_bytes, offers, budget, extra_bytes,
        first_rate, down_rate, total_propagation,
    )
    scale = first_scale * finished_rate
    end = None
    best = None
    suffix_start = 0
    for job, (r, arrival, count) in enumerate(
        zip(releases, ready, finished_bytes, strict=True)
    ):
        available = arrival.time * finished_rate
        if end is None or available >= end:
            end, suffix_start = available, job
        end += UNITS * count * first_scale
        lag = end - r * scale
        if best is None or lag > best[0]:
            best = (lag, suffix_start, job)
    if best is None:
        raise ValueError("empty workload")
    lag, q, j = best
    origin = ready[q]
    declines = tuple(islice((i for i in range(origin.response_start, q + 1) if offers[i]), min(budget,len(offers))))
    return Bound(lag, scale, origin.first, origin.response_start, q, j, declines)


def ceil_ratio(a, b):
    return (a + b - 1) // b


def lower_hull_pop(a, b, c):
    """True if b cannot improve a maximum-slope query from the right."""
    return ((b[1] - a[1]) * (c[0] - b[0])
            >= (c[1] - b[1]) * (b[0] - a[0]))


def minimum_finished_rate(ready, deadlines, finished_bytes, scale):
    """Obtain exact least positive integer kbit/s and a critical interval.

    Times in ready and deadlines are scaled microseconds by the same scale.
    None denotes infeasibility for every finite rate. Worst completion of each
    first-two-flight job can use a different allowed outcome.
    """
    if scale <= 0:
        raise ValueError("scale must be positive")
    hull = []
    work = 0
    largest = None
    previous = None
    for j, (arrive, deadline, count) in enumerate(
        zip(ready, deadlines, finished_bytes, strict=True)
    ):
        if count <= 0 or (previous is not None and arrive <= previous):
            raise ValueError("require positive Finished sizes and strictly ordered ready bounds")
        previous = arrive
        if arrive >= deadline:
            return None
        item = (arrive, work, j)
        while len(hull) > 1 and lower_hull_pop(hull[-2], hull[-1], item):
            hull.pop()
        hull.append(item)
        work += count

        def slope_fraction(p):
            return work - p[1], deadline - p[0]

        lo, hi = 0, len(hull) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            n1, d1 = slope_fraction(hull[mid])
            n2, d2 = slope_fraction(hull[mid + 1])
            if n1 * d2 >= n2 * d1:
                hi = mid
            else:
                lo = mid + 1
        n, d = slope_fraction(hull[lo])
        if largest is None or n * largest[1] > largest[0] * d:
            largest = (n, d, hull[lo][2], j)
    if largest is None:
        raise ValueError("empty workload")
    num, den, first, last = largest
    return TailReservation(ceil_ratio(UNITS * scale * num, den), first, last)
