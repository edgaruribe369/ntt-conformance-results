"""Finite Bernoulli schedules for w=1. Standard library, no simulation.

Run python3 -B bench.py to write bench.csv, or add --check to compare it.
The companion schedules.py supplies the paper's certified grid and log gains.
A schedule is a tuple of t=-ln(1-p) values played in descending order, repeated
as a complete sweep. The dyadic schedule starts each sweep at p=1. For the
single rate we repeat a one-slot sweep. There is no feedback or early stopping.

The service metric is E[min(T,m)] for the first singleton slot T (one-based,
infinite on failure) and deadline m. This charges m slots on failure. Expected
transmissions per active station assume every slot is played, even after T.
Only the left-endpoint grid has the paper's analytic quadrature certificate.
Finite comparisons use binary floating point and the binomial singleton law.
"""
import argparse
import csv
from math import ceil, exp, expm1, fsum, inf, isclose, log, log1p
from pathlib import Path
from schedules import gain, grid, minimum

OUT = Path(__file__).with_name("bench.csv")
SIZES = (64, 1024, 4096)
DENOMINATORS = (100, 10**6, 10**12)
MARGINS = tuple(i / 20 for i in range(61))  # 0, 0.05, ..., 3.00
FIELDS = ("n", "target_failure", "L", "method", "margin_B", "sweeps", "slots",
          "worst_k", "worst_failure", "minimum_gain", "expected_tx_per_device",
          "truncated_slot_k1", "truncated_slot_kn")


def require(test, context):
    if not test:
        raise AssertionError(context)


def log_rate(p):
    return inf if p == 1 else -log1p(-p)


def midpoint_search(n, target, cap):
    """Heuristic family only. Try increasing lengths, breaking ties by lower B.

    The k=2 singleton probability is at most 1/2, so smaller lengths cannot
    work. Screen k=n first. Reject on the first failure, without assuming
    monotonicity in k, length, or margin. Recheck the winner using all k.
    """
    for m in range(ceil(target / log(2)), cap + 1):
        for B in MARGINS:
            step = (log(n) + 2 * B) / m
            # Descending cell centers in log(t) on [-ln(n)-B, B].
            ts = tuple(exp(B - (j + 0.5) * step) for j in range(m))
            if fsum(gain(n, t) for t in ts) < target:
                continue
            if all(fsum(gain(k, t) for t in ts) >= target for k in range(1, n)):
                return ts, B
    raise ArithmeticError("No midpoint candidate within certified grid length")


def schedules(n, target):
    for name, sweep in (
            ("dyadic", tuple(log_rate(2.0**-j) for j in range((n-1).bit_length()+1))),
            ("single", (log_rate(1/n),))):
        per_sweep, _ = minimum(n, sweep)
        repeats = ceil(target / per_sweep)
        require((repeats-1)*per_sweep < target <= repeats*per_sweep, name)
        yield name, sweep, repeats, ""
    safe = tuple(reversed(grid(n, target, margin=3.0)))
    yield "certified", safe, 1, 3.0
    ts, B = midpoint_search(n, target, len(safe))
    yield "midpoint_heuristic", ts, 1, B


def delay(k, sweep, repeats):
    """Sum slot-entry survival over a sweep, then use a geometric series."""
    losses = [gain(k, t) for t in sweep]
    log_survival = 0.0
    one_sweep = 0.0
    for loss in losses:
        one_sweep += exp(log_survival)
        log_survival -= loss
    a = fsum(losses)
    if a == 0:
        return len(sweep) * repeats
    return one_sweep * (-expm1(-a * repeats) / -expm1(-a))


def verify(n, target, sweep, repeats, worst):
    """Independent failure-product check using p directly for every k."""
    probs = tuple(-expm1(-t) for t in sweep)
    require(all(0 < p <= 1 for p in probs), "probability range")
    require(all(a >= b for a, b in zip(probs, probs[1:])), "sweep order")
    max_failure = -1.0
    argmax = None
    for k in range(1, n+1):
        miss = 1.0
        for p in probs:
            miss *= 1.0 - k*p*(1.0-p)**(k-1)
        failure = miss**repeats
        require(failure <= exp(-target), ("target", n, k, failure))
        if failure > max_failure:
            max_failure, argmax = failure, k
    score, weight = worst
    require(weight == argmax and isclose(exp(-score), max_failure, rel_tol=1e-9),
            ("worst case", n, worst, argmax, max_failure))
    # Check the two delays without the geometric shortcut, even for p=1/n.
    for k in (1, n):
        misses = tuple(1-k*p*(1-p)**(k-1) for p in probs)
        direct, survival = 0.0, 1.0
        for _ in range(repeats):
            for miss in misses:
                direct += survival
                survival *= miss
        require(isclose(direct, delay(k, sweep, repeats), rel_tol=1e-10),
                ("delay", n, k))


def rows():
    for n in SIZES:
        for d in DENOMINATORS:
            target = log(d)
            for name, sweep, repeats, B in schedules(n, target):
                gain_per_sweep, k = minimum(n, sweep)
                score = repeats * gain_per_sweep
                require(score >= target, ("gain", n, d, name))
                verify(n, target, sweep, repeats, (score, k))
                entries = (n, 1/d, target, name, B, repeats, len(sweep)*repeats,
                           k, exp(-score), score, repeats*fsum(-expm1(-t) for t in sweep),
                           delay(1, sweep, repeats), delay(n, sweep, repeats))
                yield [format(v, ".12g") if isinstance(v, float) else str(v)
                       for v in entries]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the saved CSV")
    args = parser.parse_args()
    records = list(rows())
    require(len(records) == 36, "row count")
    if args.check:
        with OUT.open(newline="", encoding="utf-8") as f:
            reader = csv.reader(f)
            require(next(reader) == list(FIELDS), "column names")
            for i, (source, saved) in enumerate(zip(records, reader, strict=True), 2):
                for field, a, b in zip(FIELDS, source, saved, strict=True):
                    if a != b:
                        require(isclose(float(a), float(b), rel_tol=1e-10), (i, field, a, b))
        print("Verified 36 rows, every integer weight and both endpoint delays.")
    else:
        with OUT.open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(records)
        print("Wrote", OUT)


if __name__ == "__main__":
    main()
