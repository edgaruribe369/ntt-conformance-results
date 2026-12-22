# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare trusted, sorted reference and candidate token predictions offline."""
import argparse
from contextlib import ExitStack
from itertools import zip_longest
import json
import os
import sys


FIELDS = {"example_id", "position", "top1_token_id", "evaluation_id", "tokenizer_id"}
EXITS = {"MEETS": 0, "BELOW": 1, "INVALID": 2, "INSUFFICIENT": 3}


def require(ok):
    if not ok:
        raise ValueError


def label(s):
    return isinstance(s, str) and 0 < len(s) <= 256 and s.isprintable() and s == s.strip()


def unique(pairs):
    require(len(pairs) == len(dict(pairs)))
    return dict(pairs)


def rows(lines, evaluation, tokenizer, *, roster=False):
    fields = FIELDS - {"top1_token_id"} if roster else FIELDS
    previous = None
    for line in lines:
        require(len(line) <= 65536)
        obj = json.loads(line.decode("utf-8"), object_pairs_hook=unique)
        require(type(obj) is dict and obj.keys() == fields and obj["evaluation_id"] == evaluation
                and obj["tokenizer_id"] == tokenizer and label(obj["example_id"]))
        for field in (("position",) if roster else ("position", "top1_token_id")):
            require(type(obj[field]) is int and 0 <= obj[field] < 2**63)
        key = obj["example_id"], obj["position"]
        require(previous is None or previous < key)
        previous = key
        yield key, obj.get("top1_token_id")


def compare(reference, candidate, evaluation, tokenizer, expected, ppm=990000, minimum=4096, roster=None):
    require(label(evaluation) and label(tokenizer))
    require(all(type(i) is int and 0 <= i < 2**63 for i in (expected, ppm, minimum)))
    require(expected > 0 and minimum > 0 and ppm <= 1_000_000)
    trials = passed = 0
    streams = [rows(reference, evaluation, tokenizer), rows(candidate, evaluation, tokenizer)]
    if roster is not None:
        streams.append(rows(roster, evaluation, tokenizer, roster=True))
    for a, b, *planned in zip_longest(*streams):
        if planned:
            require(planned[0] is not None and a is not None and planned[0][0] == a[0])
        require(a is not None and b is not None and a[0] == b[0])
        trials += 1
        passed += a[1] == b[1]
    require(trials == expected)
    required = (trials * ppm + 999_999) // 1_000_000
    decision = ("INSUFFICIENT" if trials < minimum else
                "MEETS" if passed >= required else "BELOW")
    return dict(decision=decision, passed=passed, trials=trials, required=required,
                minimum_ppm=ppm, minimum_trials=minimum)


def demo(changes):
    for i in range(4096):
        yield json.dumps(dict(example_id="sample", position=i, top1_token_id=int(i < changes),
                              evaluation_id="demo", tokenizer_id="demo")).encode() + b"\n"


class Parser(argparse.ArgumentParser):
    def error(self, message):
        # Never echo paths, flags or values from a rejected invocation.
        raise ValueError


def main(argv=None):
    parser = Parser(prog="gate.py", description=__doc__, allow_abbrev=False)
    for name in ("reference", "candidate", "evaluation-id", "tokenizer-id"):
        parser.add_argument("--" + name)
    parser.add_argument("--roster", help="Trusted ordered position list without predictions")
    parser.add_argument("--expected-rows", type=int)
    parser.add_argument("--minimum-ppm", type=int, default=990000)
    parser.add_argument("--minimum-trials", type=int, default=4096)
    parser.add_argument("--demo", action="store_true", help="Run the in-memory synthetic example")
    try:
        a = parser.parse_args(argv)
        inputs = (a.reference, a.candidate, a.evaluation_id, a.tokenizer_id, a.expected_rows)
        if a.demo:
            require(a.roster is None and all(x is None for x in inputs))
            result = compare(demo(0), demo(40), "demo", "demo", 4096,
                             a.minimum_ppm, a.minimum_trials)
        else:
            require(all(x is not None for x in inputs))
            with ExitStack() as stack:
                ref = stack.enter_context(open(a.reference, "rb"))
                cand = stack.enter_context(open(a.candidate, "rb"))
                plan = None
                if a.roster is not None:
                    stream = stack.enter_context(open(a.roster, "rb"))
                    plan = iter(lambda: stream.readline(65537), b"")
                require(not os.path.sameopenfile(ref.fileno(), cand.fileno()))
                result = compare(iter(lambda: ref.readline(65537), b""),
                                 iter(lambda: cand.readline(65537), b""),
                                 a.evaluation_id, a.tokenizer_id, a.expected_rows,
                                 a.minimum_ppm, a.minimum_trials, roster=plan)
        result["roster_checked"] = a.roster is not None
        result["demo"] = a.demo
    except (ValueError, OSError, RecursionError):
        result = {"decision": "INVALID"}
    print(json.dumps(result, sort_keys=True))
    return EXITS[result["decision"]]


if __name__ == "__main__":
    sys.exit(main())
