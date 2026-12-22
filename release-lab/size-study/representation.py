# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Size accounting on pinned public measurements. No inference or signing."""
import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median
from struct import pack
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cohorts
import release_gate as gate


def overhead(paired=False):
    # Valid-length placeholders, never claims about the measured model files.
    def scope(marker):
        s = {k: marker*64 for k in gate.HASHES}
        s.update(generation=1, evaluation_id="size-study", tokenizer_id="fixed")
        gate.scope_ok(s)
        return s
    context = [scope("0"), scope("1")] if paired else scope("0")
    body = gate.canonical(dict(schema=1, scope=context, profile={}))
    return len(body)-len(b"{}")+gate.HEADER


def sparse(*vectors):
    counts = Counter(zip(*vectors, strict=True))
    return [list(k)+[v] for k, v in sorted(counts.items())]


def byte_size(rows):
    return len(bytes(v for row in rows for v in row))


def single(n, values):
    if not (0 < n <= 255 and 0 < len(values) <= 255):
        raise ValueError("outside the one-byte study domain")
    p = gate.histogram([n]*len(values), values)
    gate.valid_profile(p)
    marginal = {k: v for k, v in p.items() if k != "classes"}
    return dict(pilot=len(gate.canonical(p)), marginal=len(gate.canonical(marginal)),
                ordered_json=len(gate.canonical(values)), ordered_u32=len(pack(f"<{len(values)}I", *values)),
                ordered_u8=len(bytes(values)), sparse_u8=byte_size(sparse(values)))


def paired(a, b):
    joint = sparse(a, b)
    return dict(joint_json=len(gate.canonical(joint)),
                ordered_json=len(gate.canonical([a, b])),
                marginals_u8=byte_size(sparse(a))+byte_size(sparse(b)),
                joint_u8=byte_size(joint), ordered_u8=len(bytes(a))+len(bytes(b)))


def subjects(path):
    data = cohorts.read_inputs(path)
    planned = {tuple(pair) for group in ("gentle", "strong")
               for pair in data["exam/adapters.json"][group]}
    for file, rec in data.items():
        if file.startswith("exam/results/"):
            planned.remove((rec["base"], rec["adapter"]))
            if rec["positions"] != 192:
                raise ValueError("unexpected text length")
            yield rec["adapter"], 192, 96, rec["texts"]["bf16 nearest"], rec["texts"]["bf16 loud"]
    q = data["exam/qwen4/results.json"]
    if planned or q["positions"] != 240 or q["smoke"] or q["names"] != data["exam/qwen4/adapters.json"]["use"]:
        raise ValueError("unexpected cohort")
    for name in q["names"]:
        yield name, 240, 52, q["texts"][name+"|usual"], q["texts"][name+"|loud"]


def record(name, n, count, ordinary, column):
    for rows in (ordinary, column):
        cohorts.profile(rows, n, count)
    a, b = ([int(r[3]) for r in rows] for rows in (ordinary, column))
    cutoff = n//100
    return dict(adapter=name, positions_per_text=n, texts=count, ordinary=single(n, a),
                column=single(n, b), paired=paired(a, b),
                fail_to_pass=sum(x > cutoff >= y for x, y in zip(a, b)),
                pass_to_fail=sum(y > cutoff >= x for x, y in zip(a, b)))


def summary(rows):
    one = [r[k] for r in rows for k in ("ordinary", "column")]
    two = [r["paired"] for r in rows]

    def summarize(entries, key, fixed):
        return {k: dict(median_payload=median(x[k] for x in entries),
                        median_budgeted_total=fixed+median(x[k] for x in entries),
                        smaller_than_reference=sum(x[k] < x[key] for x in entries),
                        tied=sum(x[k] == x[key] for x in entries)) for k in entries[0]}

    return dict(adapters=len(rows), fail_to_pass=sum(r["fail_to_pass"] for r in rows),
                pass_to_fail=sum(r["pass_to_fail"] for r in rows),
                individual_vs_pilot=summarize(one, "pilot", overhead()),
                paired_vs_ordered_u8=summarize(two, "ordered_u8", overhead(True)),
                joint_json_smaller_than_ordered_json=sum(x["joint_json"] < x["ordered_json"]
                                                        for x in two))


def run(path):
    rows = [record(*fields) for fields in subjects(path)]
    if len(rows) != 23:
        raise ValueError("unexpected number of adapters")
    return dict(revision=cohorts.PIN, signature_budget=gate.HEADER, single_overhead=overhead(),
                paired_overhead=overhead(True), all=summary(rows),
                by_length={str(n): summary([r for r in rows if r["positions_per_text"] == n])
                           for n in (192, 240)}, payload_rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    print(json.dumps(run(parser.parse_args().source), indent=2))
