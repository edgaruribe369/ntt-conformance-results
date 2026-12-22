# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Single-transaction model component loading with optional digest overlap."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import sys

# The experiment lives beside the unmodified session reader in the repository.
SIBLING = Path(__file__).resolve().parents[1] / "session"
if (SIBLING / "session.py").is_file():
    sys.path.insert(0, str(SIBLING))
import session
from session import d

THRESHOLD = 1 << 20
WORKERS = 2


def _digest(record):
    return sha256(record).hexdigest()


def _prefix(context):
    # Same byte sequence as delivery._aad, up to the per-slot JSON name.
    return d.SEAL + sha256(d._json(context)).digest()


def load(policy, manifest, trusted, selection, *, minimum_generation, mode="overlap"):
    """Authenticate once per call. Only the caller opens records and holds keys.

    The context mode changes only construction of associated data. The view
    mode also avoids a ciphertext slice. Overlap adds two local digest workers
    for selections of at least two components, each at least one MiB.
    """
    d._require(mode in ("context", "view", "overlap"), "Invalid mode")
    items = session._snapshot(selection)
    pinned = d._policy(policy)
    d._require(d._integer(minimum_generation, 1)
               and pinned["generation"] >= minimum_generation, "Release below generation floor")
    specs = pinned["components"]
    for name, (record, key) in items:
        d._require(name in (pinned["selectable"] or specs), "Unapproved selection")
        d._require(d.OVERHEAD < len(record) <= d.OVERHEAD + specs[name]["max_bytes"]
                   and len(key) == 32, "Invalid record or key size")
    body = d._verify(manifest, trusted)
    d._require(d._json(body["policy"]) == d._json(pinned), "Policy mismatch")
    context = d._context(pinned, body["score"])
    entries = body["records"]
    d._require(type(entries) is dict and set(entries) == set(specs), "Unexpected roster")
    for slot, row in entries.items():
        d._require(type(row) is dict and set(row) == {"bytes", "sealed_sha256"}
                   and d._integer(row["bytes"], 1, specs[slot]["max_bytes"])
                   and type(row["sealed_sha256"]) is str and len(row["sealed_sha256"]) == 64
                   and all(c in "0123456789abcdef" for c in row["sealed_sha256"]),
                   "Invalid record description")
    for name, (record, _) in items:
        d._require(len(record) == entries[name]["bytes"] + d.OVERHEAD, "Record mismatch")

    prefix = _prefix(context)
    restored = {}

    def accept(item, digest):
        name, (record, key) = item
        d._require(digest == entries[name]["sealed_sha256"], "Record mismatch")
        sealed = record[12:] if mode == "context" else memoryview(record)[12:]
        try:
            restored[name] = d.AESGCM(key).decrypt(record[:12], sealed, prefix+d._json(name))
        except d.InvalidTag as exc:
            raise d.ReleaseError("Record authentication failed") from exc

    enabled = (mode == "overlap" and len(items) > 1
               and all(len(rec) >= THRESHOLD+d.OVERHEAD for _, (rec, _) in items))
    if enabled:
        # Submit only immutable record bytes. No key or plaintext argument is
        # passed to a worker. Join all workers on both success and failure.
        with ThreadPoolExecutor(max_workers=WORKERS) as pool:
            jobs = [pool.submit(_digest, record) for _, (record, _) in items]
            for item, job in zip(items, jobs):
                accept(item, job.result())
    else:
        for item in items:
            accept(item, _digest(item[1][0]))
    return restored
