"""Run two local unittest shards and emit normalized outcomes. Edgar Uribe."""
import argparse
import io
import json
import unittest

SHARDS = {
    "left": ("test_trim", "test_join"),
    "right": ("test_casefold", "test_label"),
}


class Formatting(unittest.TestCase):
    label = "ready"

    def test_trim(self):
        self.assertEqual("  first  ".strip(), "first")

    def test_join(self):
        self.assertEqual("-".join(["one", "two"]), "one-two")

    def test_casefold(self):
        self.assertEqual("TeXt".casefold(), "text")

    def test_label(self):
        self.assertEqual(self.label.upper(), "READY")


class Records(unittest.TextTestResult):
    """Store terminal callbacks, without host paths or timing noise."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.observed = []

    def addSuccess(self, test):
        super().addSuccess(test)
        self.observed.append((test.id().rsplit(".", 1)[1], "PASS"))

    def addFailure(self, test, err):
        super().addFailure(test, err)
        self.observed.append((test.id().rsplit(".", 1)[1], "FAIL"))


def collect(clean):
    events = []
    for shard, initial in SHARDS.items():
        pending = initial
        for attempt in (1, 2):
            if not pending:
                break
            suite = unittest.TestSuite()
            for name in pending:
                case = Formatting(name)
                if not clean and name == "test_label" and attempt == 1:
                    case.label = "draft"  # The sole controlled input change.
                suite.addTest(case)
            log = io.StringIO()
            result = unittest.TextTestRunner(stream=log, resultclass=Records).run(suite)
            if result.errors or tuple(n for n, _ in result.observed) != pending:
                raise RuntimeError(log.getvalue())
            for name, outcome in result.observed:
                events.append(dict(run="demo-1", shard=shard, case=name,
                                   attempt=attempt, outcome=outcome))
            pending = tuple(n for n, status in result.observed if status == "FAIL")
    return events


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clean", action="store_true",
                        help="print the all-pass comparison instead of the retry")
    args = parser.parse_args()
    retry = collect(clean=False)
    clean = collect(clean=True)
    expected = {(s, n): "PASS" for s, tests in SHARDS.items() for n in tests}
    for rows in (retry, clean):
        last = {(r["shard"], r["case"]): r["outcome"] for r in rows}
        if last != expected:
            raise RuntimeError("Unexpected final outcomes")
    failures = [r for r in retry if r["outcome"] == "FAIL"]
    repeats = [r for r in retry if r["attempt"] == 2]
    if (len(clean) != 4 or len(retry) != 5 or
            failures != [dict(run="demo-1", shard="right", case="test_label",
                              attempt=1, outcome="FAIL")] or
            repeats != [dict(run="demo-1", shard="right", case="test_label",
                             attempt=2, outcome="PASS")]):
        raise RuntimeError("Unexpected attempt history")
    for event in clean if args.clean else retry:
        print(json.dumps(event, separators=(",", ":")))


if __name__ == "__main__":
    main()
