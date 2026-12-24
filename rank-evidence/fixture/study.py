# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact probe portfolios on one pinned, offline arithmetic extraction."""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import itertools
import json
import platform
import struct
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import sys

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "source-fixture"
sys.path.insert(0, str(FIXTURE))
from verify import ARR, GAMMA, N, Q, ref  # pinned independent reference

REPO_COMMIT = "40e54de4f4131355685571f329fe841db3f910ef"
OPENSSL_COMMIT = "938b2b47eb2a7c2d12fd0f23aa14b560249883ca"
ALL = tuple(range(N))
EVEN = ALL[::2]
ODD = ALL[1::2]
ZERO = (0, 0)
BASIS = ((1, 0), (0, 1))

COMMAND = (
    "-std=c11", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
    "-shared", "-fPIC", "harness.c",
)
PROFILES = (
    ("O0", ("-O0",)),
    ("O2", ("-O2",)),
    ("O2-ubsan", ("-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all")),
)


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def bytes16(values: tuple[int, ...] | list[int]) -> bytes:
    return struct.pack(f">{len(values)}H", *values)


def span(rows):
    """Canonical row basis in F_q^2, reducing zero and scalar repeats."""
    pivot = None
    for x, y in rows:
        if (x, y) == ZERO:
            continue
        if pivot is None:
            a = pow(x or y, -1, Q)
            pivot = ((a * x) % Q, (a * y) % Q)
        elif (pivot[0] * y - pivot[1] * x) % Q:
            return BASIS
    return () if pivot is None else (pivot,)


@dataclass(frozen=True)
class Probe:
    name: str
    lhs: tuple[int, ...]
    rhs: tuple[int, ...]
    scope: tuple[int, ...] = ALL

    @property
    def identity(self):
        return digest(bytes16(self.lhs + self.rhs))

    @property
    def rows(self):
        """Row on each fixed output lane in local [first, second] basis."""
        included = set(self.scope)
        rows = []
        for lane in ALL:
            block = lane // 2 * 2
            a, b = self.lhs[block:block + 2]
            c, d = self.rhs[block:block + 2]
            even_or_odd = (a * c % Q, b * d % Q) if lane % 2 == 0 else (
                a * d % Q, b * c % Q,
            )
            rows.append(even_or_odd if lane in included else ZERO)
        return tuple(rows)


def uniform(name, local, scope=ALL, enabled=None):
    """Broadcast a local tuple to the authorized blocks of a vector."""
    lhs, rhs = [], []
    for block in range(N // 2):
        a, b, c, d = local if enabled is None or block in enabled else (0,) * 4
        lhs.extend((a, b))
        rhs.extend((c, d))
    return Probe(name, tuple(lhs), tuple(rhs), scope)


def unit_task(scope, index):
    return tuple(BASIS[index] if i in scope else ZERO for i in ALL)


ISOLATES = (
    uniform("even-constant", (1, 0, 1, 0)),
    uniform("even-quadratic", (0, 1, 0, 1)),
    uniform("odd-first-cross", (1, 0, 0, 1)),
    uniform("odd-second-cross", (0, 1, 1, 0)),
)
MIXED = (
    uniform("mixed-calibration", (1, 1, 1, 1)),
    uniform("mixed-20-6", (5, 2, 4, 3)),
    uniform("mixed-30-8", (6, 2, 5, 4)),
)
TASKS = (unit_task(EVEN, 0), unit_task(EVEN, 1), unit_task(ODD, 0), unit_task(ODD, 1))
LIMITED_BLOCKS = (
    uniform("lure-96", (1, 0, 1, 0), enabled=set(range(48)) | set(range(64, 112))),
    uniform("first-64", (1, 0, 1, 0), enabled=set(range(64))),
    uniform("second-64", (1, 0, 1, 0), enabled=set(range(64, 128))),
)


@dataclass(frozen=True)
class Scenario:
    name: str
    tasks: tuple
    catalog: tuple[Probe, ...]
    existing: tuple[Probe, ...] = ()


SCENARIOS = (
    Scenario("cold-identical-support", TASKS, ISOLATES + MIXED),
    Scenario("warm-full-scope", TASKS, ISOLATES + MIXED[1:], MIXED[:1]),
    Scenario("warm-isolates-only", TASKS, ISOLATES, MIXED[:1]),
    Scenario("warm-even-scope", TASKS, ISOLATES + MIXED, (
        uniform("mixed-calibration-even-receipt", (1, 1, 1, 1), EVEN),
    )),
    Scenario("limited-block-catalog", TASKS[:1], LIMITED_BLOCKS),
)
ALL_PROBES = {
    p.name: p for case in SCENARIOS for p in case.catalog + case.existing
}
ROWS = {name: p.rows for name, p in ALL_PROBES.items()}


def span_vector(row_lists):
    rows = tuple(row_lists)
    return tuple(span(row[i] for row in rows) for i in ALL)


def implies(spanning, tasks):
    if not tasks:
        return True
    for i in ALL:
        if len(spanning[i]) == 2:
            continue
        for task in tasks:
            if span((*spanning[i], task[i])) != spanning[i]:
                return False
    return True


def minimum_plans(catalog, spans, tasks):
    for size in range(len(catalog) + 1):
        plans = [
            choices for choices in itertools.combinations(catalog, size)
            if implies(spans[choices], tasks)
        ]
        if plans:
            return plans
    raise ValueError("No approved portfolio supplies the target equations")


def residual_rank(spanning, tasks):
    return sum(
        len(span((*spanning[i], *(task[i] for task in tasks)))) - len(spanning[i])
        for i in ALL
    )


def analyze(scenario):
    order = tuple(p.name for p in scenario.catalog)
    existing = tuple(p.name for p in scenario.existing)
    assert len({p.identity for p in scenario.catalog}) == len(order)
    spans = {}
    for size in range(len(order) + 1):
        for names in itertools.combinations(order, size):
            spans[names] = span_vector(ROWS[n] for n in existing + names)

    solo = [minimum_plans(order, spans, (task,)) for task in scenario.tasks]
    independent = tuple(name for plans in solo for name in plans[0])

    def union(plan):
        selected = set(plan)
        return tuple(name for name in order if name in selected)

    coordinated = min(
        (union(itertools.chain.from_iterable(plan)) for plan in itertools.product(*solo)),
        key=lambda x: (len(x), x),
    )
    exact = minimum_plans(order, spans, scenario.tasks)[0]
    greedy = ()
    while not implies(spans[greedy], scenario.tasks):
        remaining = [name for name in order if name not in greedy]
        greedy = min(
            (union((*greedy, name)) for name in remaining),
            key=lambda x: residual_rank(spans[x], scenario.tasks),
        )

    rank_given = spans[()]
    deficit = [
        len(span((*rank_given[i], *(task[i] for task in scenario.tasks)))) - len(rank_given[i])
        for i in ALL
    ]
    plans = {
        "isolated_tasks": independent,
        "isolated_tasks_input_dedup": union(independent),
        "best_coordinated_taskwise_optima": coordinated,
        "greedy_residual_rank": greedy,
        "joint_exact": exact,
    }
    assert len(exact) <= len(coordinated) <= len(union(independent)) <= len(independent)
    for names in plans.values():
        assert implies(spans[union(names)], scenario.tasks)

    return {
        "name": scenario.name,
        "existing_receipts": existing,
        "candidate_inputs": order,
        "tasks": len(scenario.tasks),
        "sum_per_lane_rank_deficit": sum(deficit),
        "max_per_lane_rank_deficit": max(deficit),
        "approved_subsets_enumerated": len(spans),
        "plans": plans,
        "individually_optimal_choices_per_task": [len(optima) for optima in solo],
    }


def gate_compiler_controls():
    """Actual feature rows, modeled precedence and pending-exit predicates."""
    events = frozenset(("build", "arithmetic", "interop", "release"))
    ancestors = {
        "build": frozenset(),
        "arithmetic": frozenset(("build",)),
        "interop": frozenset(("build",)),
        "release": events - {"release"},
    }
    ideals = tuple(
        frozenset(gate)
        for k in range(len(events) + 1)
        for gate in itertools.combinations(sorted(events), k)
        if all(ancestors[e].issubset(gate) for e in gate)
    )
    a, b = frozenset(("arithmetic",)), frozenset(("interop",))
    known = (ROWS[MIXED[0].name],)
    raw_pending = (
        (a, TASKS[0]),
        (b, TASKS[1]),
        (a | b, ROWS[MIXED[1].name]),
    )
    # Add independent odd-lane evidence to each singleton source, so the
    # mixed target is contained while both exits are pending.
    preserving = raw_pending + ((a, TASKS[2]), (b, TASKS[3]))
    nonpreserving = raw_pending

    def test(obligations):
        def anchored(gate):
            return span_vector(known + tuple(
                row for exits, row in obligations if gate.isdisjoint(exits)
            ))

        def expand(spaces):
            return tuple(span(
                coordinate for space in spaces for coordinate in space[i]
            ) for i in ALL)

        base = anchored(events)
        omit = {
            e: anchored(frozenset(g for g in events if g != e and e not in ancestors[g]))
            for e in events
        }
        spans_match = sum(
            anchored(gate) == expand([base, *(omit[e] for e in sorted(events - gate))])
            for gate in ideals
        )
        obstruction_counts = [
            sum(
                span((*combined[i], row[i])) != combined[i] for i in ALL
            )
            for exits, row in obligations
            for combined in (expand([base, *(omit[e] for e in sorted(exits))]),)
        ]
        assert (spans_match == len(ideals)) == (max(obstruction_counts) == 0)
        return {
            "legal_gates": len(ideals),
            "exact_singleton_compilation_gate_matches": spans_match,
            "unrepresented_output_lanes_per_obligation": obstruction_counts,
        }

    return {
        "scope": "modeled gates and obligation exit roles using normalized fixture feature rows",
        "preserving": test(preserving),
        "independent_multi_exit": test(nonpreserving),
    }


def run_probe(lib, probe, artifact_hash, model_hash):
    compare = lib.fixture_mul
    actual = ARR()
    assert compare(actual, ARR(*probe.lhs), ARR(*probe.rhs)) == 1
    expected = ref(probe.lhs, probe.rhs)
    assert all(0 <= actual[i] < Q and actual[i] == expected[i] for i in probe.scope)
    outputs = [actual[i] for i in probe.scope]
    return {
        "build_sha256": artifact_hash,
        "model_sha256": model_hash,
        "input_sha256": probe.identity,
        "scope_sha256": digest(bytes16(probe.scope)),
        "compared_output_sha256": digest(bytes16(outputs)),
        "coordinates_compared": len(probe.scope),
    }


def validate_receipt(receipt, recorded_probe, requested_probe, artifact_hash, model_hash):
    """Bind a previously observed local record to its verified lane scope."""
    return (
        receipt["build_sha256"] == artifact_hash
        and receipt["model_sha256"] == model_hash
        and receipt["input_sha256"] == recorded_probe.identity == requested_probe.identity
        and receipt["scope_sha256"] == digest(bytes16(recorded_probe.scope))
        and receipt["coordinates_compared"] == len(recorded_probe.scope)
        and set(requested_probe.scope).issubset(recorded_probe.scope)
    )


def receipt_controls(receipts, artifact_hash, model_hash):
    full = MIXED[0]
    partial = SCENARIOS[3].existing[0]
    record = receipts[partial.name]
    altered = "0" * 64
    flags = {
        "identical_receipt_accepted": validate_receipt(record, partial, partial, artifact_hash, model_hash),
        "scope_contraction_accepted": validate_receipt(receipts[full.name], full, partial, artifact_hash, model_hash),
        "scope_expansion_rejected": not validate_receipt(record, partial, full, artifact_hash, model_hash),
        "scope_relabeling_rejected": not validate_receipt(record, full, full, artifact_hash, model_hash),
        "changed_input_rejected": not validate_receipt(record, partial, MIXED[1], artifact_hash, model_hash),
        "changed_build_rejected": not validate_receipt(record, partial, partial, altered, model_hash),
        "changed_model_rejected": not validate_receipt(record, partial, partial, artifact_hash, altered),
    }
    assert all(flags.values())
    return flags


def source_hashes():
    hashes = {}
    for line in (FIXTURE / "SHA256SUMS").read_text().splitlines():
        expected, filename = line.split()
        path = FIXTURE / filename
        if path.is_file():
            assert digest(path.read_bytes()) == expected, f"Source hash mismatch: {path}"
            hashes[filename] = expected
    expected_paths = {
        f"./{p.relative_to(FIXTURE)}"
        for p in FIXTURE.rglob("*") if p.is_file() and p.name != "SHA256SUMS"
    }
    assert set(hashes) == expected_paths
    return hashes


def run(compiler_executable):
    compiler = subprocess.check_output([compiler_executable, "--version"], text=True).splitlines()[0]
    hashes = source_hashes()
    model_hash = digest(json.dumps({
        "field": Q, "rows": ROWS, "pinned": hashes, "probes": {
            name: p.identity for name, p in ALL_PROBES.items()
        },
        "study.py": digest(Path(__file__).read_bytes()),
    }, sort_keys=True).encode())
    analyses = [analyze(scenario) for scenario in SCENARIOS]
    builds = {}
    with tempfile.TemporaryDirectory(dir=HERE) as work:
        for label, flags in PROFILES:
            path = Path(work) / f"{label}.so"
            assert not path.exists()
            argv = [compiler_executable, *COMMAND, *flags, "-o", str(path)]
            subprocess.run(argv, cwd=FIXTURE, check=True)
            artifact_hash = digest(path.read_bytes())
            lib = ctypes.CDLL(str(path))
            lib.fixture_mul.argtypes = [ctypes.POINTER(ctypes.c_uint16)] * 3
            lib.fixture_mul.restype = ctypes.c_int
            lib.fixture_root.argtypes = [ctypes.c_uint]
            lib.fixture_root.restype = ctypes.c_uint16
            assert [lib.fixture_root(i) for i in range(N // 2)] == GAMMA
            receipts = {
                n: run_probe(lib, p, artifact_hash, model_hash) for n, p in ALL_PROBES.items()
            }
            binding_controls = receipt_controls(receipts, artifact_hash, model_hash)
            runs = {}
            for analysis in analyses:
                for name in analysis["existing_receipts"]:
                    probe = ALL_PROBES[name]
                    assert validate_receipt(receipts[name], probe, probe, artifact_hash, model_hash)
                # The catalog check above evaluates each candidate once. The
                # following calls replay each planned schedule separately.
                runs[analysis["name"]] = {}
                for plan, names in analysis["plans"].items():
                    coordinates = 0
                    for name in names:
                        observed = run_probe(lib, ALL_PROBES[name], artifact_hash, model_hash)
                        assert observed == receipts[name]
                        coordinates += observed["coordinates_compared"]
                    runs[analysis["name"]][plan] = {
                        "fresh_full_vector_calls": len(names),
                        "coordinates_compared": coordinates,
                    }
            builds[label] = {
                "compiler_flags": flags,
                "artifact_sha256": artifact_hash,
                "root_table_entries_verified": len(GAMMA),
                "candidate_replay_receipts": receipts,
                "receipt_binding_controls": binding_controls,
                "schedule_replays": runs,
            }
    assert len({b["artifact_sha256"] for b in builds.values()}) == len(PROFILES)
    for name in ALL_PROBES:
        observed = [b["candidate_replay_receipts"][name] for b in builds.values()]
        assert len({x["build_sha256"] for x in observed}) == len(PROFILES)
        assert len({x["compared_output_sha256"] for x in observed}) == 1
        assert all(not validate_receipt(record, ALL_PROBES[name], ALL_PROBES[name], other["build_sha256"], model_hash)
                   for record, other in itertools.permutations(observed, 2))

    return {
        "parent_fixture_commit": REPO_COMMIT,
        "openssl_source_commit": OPENSSL_COMMIT,
        "machine": platform.machine(),
        "compiler": compiler,
        "source_sha256": hashes,
        "study_model_sha256": model_hash,
        "scenarios": analyses,
        "gate_compiler_controls": gate_compiler_controls(),
        "builds": builds,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="cc", help="GCC-compatible compiler executable")
    args = parser.parse_args()
    print(json.dumps(run(args.cc), indent=2, sort_keys=True))
