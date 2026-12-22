# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay six-bit Row and Contrast profiles on trusted, local trained-router files.

The signed profile covers reference agreement. Correctness changes against the
held-out text are additional diagnostics calculated locally from the same streams.
Each seed sees the same 128 consecutive blocks, not separate independent samples.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey

import release_gate as gate


START, BLOCK, COUNT = 1_083_000, 128, 16_384
METHODS = ("row", "contrast")
SEEDS = range(401, 413)
TARGET, MINIMUM = 990000, 4096
TOKENIZER = "sorted-corpus-bytes-v1"
EVALUATION = "tiny-shakespeare-1083000-block128-v1"


def digest(data):
    return sha256(data).hexdigest()


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def model_id(weights, method="fp32", packed=None):
    """Hash a canonical manifest of the exact little-endian or packed model bytes."""
    parts = {}
    for key, tensor in weights.items():
        compressed = key == "router" and packed is not None
        raw = packed if compressed else tensor.astype("<f4").tobytes(order="C")
        parts[key] = dict(shape=list(tensor.shape), bytes=len(raw), sha256=digest(raw),
                          codec=f"router-{method}-6-v1" if compressed else "fp32-le-c")
    return digest(gate.canonical({"schema": "char-moe-v1", "parts": parts}))


def diagnostics(reference, candidate, truth):
    """Count changes without using the gate's profile or the saved experiment."""
    good, new = reference == truth, candidate == truth
    pos = int(np.count_nonzero(~good & new))
    neg = int(np.count_nonzero(good & ~new))
    wrong = int(np.count_nonzero((reference != candidate) & ~good & ~new))
    require(int(new.sum()) - int(good.sum()) == pos-neg, "incorrect flip accounting")
    return dict(reference_correct=int(good.sum()), correct=int(new.sum()), positive_flips=pos,
                negative_flips=neg, both_wrong_changes=wrong)


def receipt(ids, roster, reference, candidate, private):
    left = reference.astype("<u4").tobytes()
    right = candidate.astype("<u4").tobytes()
    scope = dict(**ids, reference=digest(left), candidate=digest(right),
                 roster=digest(roster), evaluation_id=EVALUATION, tokenizer_id=TOKENIZER,
                 generation=1)
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "roster.json").write_bytes(roster)
        (root / "reference.u32").write_bytes(left)
        (root / "candidate.u32").write_bytes(right)
        profile = gate.measure(root, scope, chunk=1009)  # Deliberately straddle block boundaries.
    signed = gate.sign(profile, scope, private)
    verified = gate.verify(signed, scope, tuple(k.public_key() for k in private))
    require(verified == profile, "profile round trip")
    overall, every = (gate.assess(verified, TARGET, MINIMUM, p)
                      for p in ("overall", "every-example"))
    # Direct equality checks are independent of the packed stream reader and its histogram.
    sizes = [int(np.count_nonzero(reference[i:i+BLOCK] != candidate[i:i+BLOCK]))
             for i in range(0, COUNT, BLOCK)]
    missed = sum(100 * m > BLOCK for m in sizes)
    require(sum(sizes) == overall["mismatches"] and overall["trials"] == COUNT
            and missed == overall["examples_below_target"] == every["examples_below_target"]
            and (every["decision"] == "MEETS") == (missed == 0), "profile disagrees with direct counts")
    return dict(scope_sha256=digest(gate.canonical(scope)), signed_bytes=len(signed),
                mismatches=overall["mismatches"], examples_below_target=missed,
                overall=overall["decision"], every_example=every["decision"])


def validate(row, archived, earlier, shipping):
    """Check archived model counts, earlier JSONL scoring and original release decisions."""
    seed, method = row["seed"], row["method"]
    a = archived[seed]["6"][method]
    b, c = earlier[seed, "6_"+method], shipping[seed, method]
    m = row["mismatches"]
    require(row["reference_correct"] == archived[seed]["fp"]["correct"]
            and row["correct"] == a["correct"] and a["n"] == b["trials"] == COUNT
            and m == a["next_disagree"] == b["flips"] == c["disagreements"]
            and m == row["positive_flips"] + row["negative_flips"] + row["both_wrong_changes"]
            and row["overall"] == b["decision"]
            and (row["overall"] == "MEETS") == (c["decision"] == "loaded")
            and row["router_bytes"] == a["bytes"] == c["router_bytes"],
            f"archive mismatch at seed {seed}, method {method}")


def summarize(rows):
    return dict(cases=len(rows), trials=len(rows)*COUNT, examples=len(rows)*(COUNT//BLOCK),
                **{k:sum(r[k] for r in rows) for k in
                   ("reference_correct", "correct", "positive_flips", "negative_flips",
                    "both_wrong_changes", "mismatches", "examples_below_target")},
                overall_meets=sum(r["overall"] == "MEETS" for r in rows),
                every_example_meets=sum(r["every_example"] == "MEETS" for r in rows),
                min_signed_bytes=min(r["signed_bytes"] for r in rows),
                max_signed_bytes=max(r["signed_bytes"] for r in rows))


def replay(corpus, models, study):
    # The study argument names trusted local source code, never a fetched repository.
    sys.path.insert(0, str(study.resolve()))
    from train import CORPUS, CTX
    from contrast import serialize, restore
    from evaluate import Evaluation

    contents = corpus.read_bytes()
    require(digest(contents) == CORPUS and CTX == 16, "unexpected corpus or context")
    alphabet = {value: i for i, value in enumerate(sorted(set(contents)))}
    data = np.fromiter((alphabet[c] for c in contents), dtype=np.int64)
    labels = data[START+CTX:START+CTX+COUNT]
    files = ("train.py", "contrast.py", "evaluate.py")
    protocol = dict(schema="teacher-forced-top1-v1", corpus_sha256=CORPUS,
                    code_sha256={file:digest((study/file).read_bytes()) for file in files},
                    tokenizer_id=TOKENIZER, evaluation_id=EVALUATION, context_bytes=CTX,
                    start_byte=START, first_target_byte=START+CTX, trials=COUNT,
                    consecutive_targets_per_block=BLOCK, context_resets_between_blocks=False,
                    token_encoding="uint32-le", top1_tie="lowest-index", bits=6,
                    methods=list(METHODS), minimum_ppm=TARGET, minimum_trials=MINIMUM)
    protocol_hash = digest(gate.canonical(protocol))
    roster = gate.canonical(dict(evaluation_id=EVALUATION, tokenizer_id=TOKENIZER,
                         examples=[[f"block-{i:03d}", BLOCK] for i in range(COUNT//BLOCK)]))
    read = lambda name: json.loads((study/name).read_text(encoding="utf-8"))
    archived = {r["seed"]:r for r in read("contrast.json")["results"]}
    earlier = {(r["seed"],r["method"]):r for r in read("gate-replay.json") if r["group"]=="followup"}
    shipping = {(r["seed"],r["method"]):r for r in read("shipping.json") if r["bits"]==6}
    private = Ed25519PrivateKey.generate(), MLDSA65PrivateKey.generate()
    rows = []
    for seed in SEEDS:
        with np.load(models/f"{seed}.npz", allow_pickle=False) as checkpoint:
            weights = dict(checkpoint)
        model = Evaluation(weights, data, START, COUNT)
        require(np.array_equal(labels, model.truth), "target indexing")
        for method in METHODS:
            raw = serialize(weights["router"], 6, method)
            predictions = model.predict(restore(raw, 6, method))[0].argmax(1)
            ids = dict(reference_model=model_id(weights),
                       candidate_model=model_id(weights, method, raw), protocol=protocol_hash)
            row = dict(seed=seed, method=method, router_bytes=len(raw),
                       reference_model=ids["reference_model"], candidate_model=ids["candidate_model"],
                       **diagnostics(model.winner, predictions, labels),
                       **receipt(ids, roster, model.winner, predictions, private))
            validate(row, archived, earlier, shipping)
            rows.append(row)
    return dict(protocol=protocol, protocol_sha256=protocol_hash, roster_sha256=digest(roster),
                compared_archives=["contrast.json", "gate-replay.json", "shipping.json"],
                summary={m:summarize([r for r in rows if r["method"] == m]) for m in METHODS},
                cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", type=Path, help="Pinned local input.txt")
    parser.add_argument("models", type=Path, help="Directory containing 401.npz through 412.npz")
    parser.add_argument("--study", type=Path, default=Path(__file__).resolve().parents[1]/"trained-router",
                        help="Trusted local source and results directory")
    args = parser.parse_args()
    print(json.dumps(replay(args.corpus, args.models, args.study), indent=2, allow_nan=False))
