"""Regenerate with python3 -B study.py. Verify offline with python3 -B study.py --check."""
import argparse
import csv
import io
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path

from collector import Collector, dec, iid_bias, rounded_bias


SIZES = (2, 4, 8, 16, 32, 64, 128)
TARGET = Q(99, 100)
RATE = 1_000_000


def scenarios(m):
    yield "fair", Q(1, 2)
    yield "half", Q(1, 2*m)
    yield "nominal", Q(1, m)
    if m >= 4:
        yield "high", Q(3, 2*m)
        yield "double", Q(2, m)
    if m >= 8:
        yield "eighth_bit", Q(7, 32)


def checked_deadline(law, target, union=False, hint=None):
    n = law.deadline(target, union, hint)
    if n is not None:
        if not (law.bounds(n-1, union)[1] < target <= law.bounds(n, union)[0]):
            raise ArithmeticError("Adjacent integers do not certify threshold")
    return n


def report_deadlines():
    yield ("m scenario q_fraction bit_p aggregate local idle mean_attempts target "
           "fixed_n union_n poisson_mean poisson_at_fixed_n "
           "target_minus_cdf_previous cdf_minus_target fixed_seconds "
           "direct_n direct_seconds").split()
    for m in SIZES:
        for label, q in scenarios(m):
            law = Collector.paired(m, q)
            mean = law.mean()
            for target in (Q(95,100), TARGET, Q(999,1000)):
                t = law.poisson_deadline(target)
                n = checked_deadline(law, target, hint=t)
                u = checked_deadline(law, target, union=True)
                assert n <= u and abs(law.poisson(t)-dec(target)) < D("1e-65")
                yield (m, label, str(q), iid_bias(q), law.g, law.a, 1-law.g-m*law.a,
                       mean, target, n, u, t, law.poisson(n),
                       dec(target)-law.cdf(n-1), law.cdf(n)-dec(target),
                       Q(n, RATE), m+1, Q(m+1, RATE))


def sensitivity_cases(m):
    q = Q(1,m)
    yield "nominal", "", q, Q(1), False
    for b in (4, 6, 8, 10, 12):
        p = rounded_bias(m, b)
        yield "round_bit", b, 2*p*(1-p), Q(1), False
    yield "eighth_bit", "", Q(7,32), Q(1), False
    for drift in (-25, -10, 10, 25):
        yield "mismatch_drift_percent", drift, q*(1+Q(drift,100)), Q(1), False
    for theta in (Q(9,10), Q(1,2), Q(1,10)):
        yield "thin_all_locals", "", q, theta, False
        yield "thin_one_local", "", q, theta, True


def report_stress():
    yield ("m scenario setting bit_p q_fraction theta fixed_nominal_n "
           "coverage_by_nominal_n required_n required_seconds ratio_to_nominal").split()
    for m in SIZES[2:]:
        baseline = checked_deadline(Collector.paired(m, Q(1,m)), TARGET)
        for name, setting, q, theta, single in sensitivity_cases(m):
            law = Collector.paired(m, q, theta=theta, single=single)
            n = checked_deadline(law, TARGET)
            lo, hi = law.bounds(baseline)
            if n is None:
                chance = D(0)
                assert q == 0 and hi == 0
            elif hi < Q(1, 10**20):
                chance = "<1e-20"
            else:
                chance = dec((lo+hi)/2)
            yield (m, name, setting, iid_bias(q), str(q), theta, baseline, chance,
                   n, Q(n, RATE) if n else None, Q(n,baseline) if n else None)


def report_limit():
    yield ("m offset fixed_n scaled_time fixed_cdf poisson_at_n "
           "gumbel_at_scaled_time gumbel_at_offset mean_times_local_minus_log_m").split()
    for m in SIZES:
        law = Collector.paired(m, Q(1,m))
        logm = D(m).ln()
        for x in (-1, 0, 1, 2, 4):
            if x + logm <= 0:
                continue
            n = int((x+logm)/dec(law.a))
            z = n*dec(law.a)-logm
            yield (m, x, n, z, law.cdf(n), law.poisson(n), (-(-z).exp()).exp(),
                   (-D(-x).exp()).exp(), dec(law.mean()*law.a)-logm)


def display(x):
    if x is None:
        return "infinite"
    if isinstance(x, (Q, D)):
        return format(dec(x), ".14g")
    return str(x)


def generate(check):
    with localcontext() as ctx:
        ctx.prec = 85
        for name, f in [("deadlines", report_deadlines), ("stress", report_stress),
                        ("limit", report_limit)]:
            path = Path(__file__).with_name(name+".csv")
            buf = io.StringIO()
            writer = csv.writer(buf, lineterminator="\n")
            for i, row in enumerate(f()):
                writer.writerow(map(display, row))
            data = buf.getvalue().encode("utf-8")
            if check:
                if path.read_bytes() != data:
                    raise AssertionError(f"Mismatch in {path.name}")
            else:
                path.write_bytes(data)
            print(path.name, i, "records")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify tables without writes")
    generate(parser.parse_args().check)

