"""Offline fixture for one historical authorized-restore decision. Python 3.11+."""
from dataclasses import dataclass, replace
import unittest

WINDOWS, PER_WINDOW = 4, 25
N = WINDOWS * PER_WINDOW
LIMIT_MS = 100
SPACING_MS = 10


@dataclass(frozen=True)
class Attempt:
    slot: int
    scheduled_ms: int
    path: str = "approved-destination"
    result: str = "validated"
    job_ms: int | None = 80
    check_ms: int | None = 95


@dataclass(frozen=True)
class Window:
    index: int
    start_ms: int
    end_ms: int
    attempts: tuple[Attempt, ...]
    writer: str = "drill-agent"
    generation: int = 7
    schema: str = "schedule-v1"
    overflow: bool = False


@dataclass(frozen=True)
class Audit:
    verdict: str
    detail: str
    on_time: int | None = None
    late: int | None = None
    failed: int | None = None


def fixture():
    """The frozen manifest specifies exactly one attempt per scheduled slot."""
    return tuple(Window(i, i * PER_WINDOW * SPACING_MS, (i+1) * PER_WINDOW * SPACING_MS,
                        tuple(Attempt(s, s * SPACING_MS)
                              for s in range(i * PER_WINDOW, (i+1) * PER_WINDOW)))
                 for i in range(WINDOWS))


def integer(x):
    return type(x) is int and x >= 0


def audit(reports):
    """A verdict requires complete evidence under the fixture's fixed contract."""
    def unknown(why):
        return Audit("INDETERMINATE", why)

    seen = set()
    good = late = failed = 0
    for w in reports:
        if not integer(w.index) or w.index >= WINDOWS or w.index in seen:
            return unknown("unknown or duplicate window")
        seen.add(w.index)
        width = PER_WINDOW * SPACING_MS
        if (not integer(w.start_ms) or not integer(w.end_ms) or
                (w.start_ms, w.end_ms) != (w.index * width, (w.index+1) * width)):
            return unknown("misaligned reporting interval")
        if (w.writer != "drill-agent" or not integer(w.generation) or
                w.generation != 7 or w.schema != "schedule-v1" or w.overflow is not False):
            return unknown("writer, generation, schema or overflow")
        expected = set(range(w.index * PER_WINDOW, (w.index+1) * PER_WINDOW))
        for a in w.attempts:
            if not integer(a.slot) or a.slot not in expected:
                return unknown("duplicate or out-of-scope attempt")
            expected.remove(a.slot)
            if not integer(a.scheduled_ms) or a.scheduled_ms != a.slot * SPACING_MS:
                return unknown("scheduled time mismatch")
            if a.path != "approved-destination":
                return unknown("wrong restore path")
            if a.result in ("denied", "timeout"):
                if a.job_ms is not None or a.check_ms is not None:
                    return unknown("inconsistent terminal record")
                failed += 1
            elif a.result in ("validated", "check_failed"):
                if not integer(a.job_ms) or not integer(a.check_ms) or a.check_ms < a.job_ms:
                    return unknown("missing or inconsistent validation evidence")
                if a.result == "check_failed":
                    failed += 1
                elif a.check_ms > LIMIT_MS:
                    late += 1
                else:
                    good += 1
            else:
                return unknown("unresolved terminal state")
        if expected:
            return unknown("missing scheduled attempt")
    if len(seen) != WINDOWS:
        return unknown("missing window")
    decision = "PASS" if 100 * good >= 95 * N else "FAIL"
    return Audit(decision, "complete historical cohort", good, late, failed)


def exact_delta(start, stop, modulus, upper, same_epoch):
    """Unique lift, conditional on a trustworthy continuity flag and increment cap."""
    if same_epoch is not True or not all(map(integer, (start, stop, modulus, upper))):
        return None
    if modulus < 2 or max(start, stop) >= modulus:
        return None
    least = (stop - start) % modulus
    return least if least <= upper < least + modulus else None


def change(reports, count, **fields):
    return tuple(replace(w, attempts=tuple(replace(a, **fields) if a.slot < count else a
                                           for a in w.attempts)) for w in reports)


class RestoreChecks(unittest.TestCase):
    def test_deadline_boundary(self):
        sample = change(fixture(), N, check_ms=100)
        self.assertEqual(audit(reversed(sample)).on_time, 100)
        self.assertEqual(audit(change(sample, 5, check_ms=101)),
                         Audit("PASS", "complete historical cohort", 95, 5, 0))
        self.assertEqual(audit(change(sample, 6, check_ms=101)).verdict, "FAIL")

    def test_explicit_failures_stay_in_denominator(self):
        for outcome in ("denied", "timeout"):
            rejected = change(fixture(), 6, result=outcome, job_ms=None, check_ms=None)
            self.assertEqual(audit(rejected), Audit("FAIL", "complete historical cohort", 94, 0, 6))

    def test_job_completion_is_insufficient(self):
        good = fixture()
        bad = change(good, 6, result="check_failed")
        jobs = lambda cohort: [a.job_ms for w in cohort for a in w.attempts]
        self.assertEqual(jobs(good), jobs(bad))
        self.assertEqual((audit(good).verdict, audit(bad).verdict), ("PASS", "FAIL"))

    def test_coarse_time_is_insufficient(self):
        good = change(fixture(), N, check_ms=100)
        bad = change(good, 6, check_ms=101)
        bins = lambda cohort: [a.check_ms // 10 for w in cohort for a in w.attempts]
        self.assertEqual(bins(good), bins(bad))
        self.assertEqual((audit(good).verdict, audit(bad).verdict), ("PASS", "FAIL"))

    def test_windows(self):
        r = fixture()
        for batch in (r[1:], r + r[:1], (r[1],) + r[1:]):
            self.assertEqual(audit(batch).verdict, "INDETERMINATE")
        for fields in (dict(start_ms=1, end_ms=251), dict(writer="other"), dict(generation=8),
                       dict(schema="v2"), dict(overflow=True)):
            self.assertEqual(audit((replace(r[0], **fields),) + r[1:]).verdict, "INDETERMINATE")

    def test_evidence(self):
        for fields in (dict(slot=1, scheduled_ms=10), dict(scheduled_ms=1), dict(path="other"),
                       dict(result="pending"), dict(check_ms=None), dict(check_ms=79),
                       dict(result="timeout"), dict(job_ms=False)):
            self.assertEqual(audit(change(fixture(), 1, **fields)).verdict, "INDETERMINATE")
        r = fixture()
        self.assertEqual(audit((replace(r[0], attempts=r[0].attempts[1:]),) + r[1:]).verdict,
                         "INDETERMINATE")

    def test_wrap_is_not_a_reset(self):
        self.assertEqual(exact_delta(250, 4, 256, 265, True), 10)
        self.assertIsNone(exact_delta(250, 4, 256, 266, True))  # 10 and 266 both fit
        self.assertIsNone(exact_delta(250, 4, 256, 9, True))    # neither fits
        self.assertIsNone(exact_delta(250, 4, 256, 10, False))  # continuity lost


if __name__ == "__main__":
    unittest.main()
