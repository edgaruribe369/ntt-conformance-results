# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One local selection, one immutable manifest, no persistent verification state."""
from pathlib import Path
from hashlib import sha256
import sys

HERE = Path(__file__).resolve().parent
for root in (HERE.parents[1], HERE.parents[1] / "public"):
    package = root / "trained-router" / "delivery"
    if (package / "delivery.py").is_file():
        break
else:
    raise ImportError("Expected ../../trained-router/delivery/delivery.py in the project")
sys.path.insert(0, str(package.parent))
try:
    from delivery import delivery as d
finally:
    sys.path.pop(0)
if Path(d.__file__).resolve() != package / "delivery.py":
    raise ImportError("Loaded unexpected delivery library")


def _snapshot(selection):
    """Take references only to immutable strings and bytes supplied by a local caller."""
    d._require(type(selection) is dict and selection, "Expected a nonempty selection")
    items = tuple(selection.items())
    for slot, pair in items:
        d._require(d._text(slot) and type(pair) is tuple and len(pair) == 2
                   and all(type(b) is bytes for b in pair), "Invalid selection")
    return items


def separate(policy, manifest, trusted, selection, *, minimum_generation):
    """Invoke the original reader once per requested slot, preserving result order."""
    return {slot: d.open_component(policy, slot, manifest, record, key, trusted,
                                   minimum_generation=minimum_generation)
            for slot, (record, key) in _snapshot(selection)}


def together(policy, manifest, trusted, selection, *, minimum_generation):
    """Authorize the full inventory once, then authenticate each selected record."""
    items = _snapshot(selection)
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
    restored = {}
    for name, (record, key) in items:
        entry = entries[name]
        d._require(len(record) == entry["bytes"] + d.OVERHEAD
                   and sha256(record).hexdigest() == entry["sealed_sha256"], "Record mismatch")
        try:
            restored[name] = d.AESGCM(key).decrypt(record[:12], record[12:], d._aad(context, name))
        except d.InvalidTag as exc:
            raise d.ReleaseError("Record authentication failed") from exc
    return restored
