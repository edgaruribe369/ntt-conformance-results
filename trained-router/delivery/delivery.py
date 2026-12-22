# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Bind component metadata and an issuer's measured quality claim to a release."""
import base64
from dataclasses import asdict, dataclass
from hashlib import sha256
import json
import os

from cryptography.exceptions import InvalidSignature, InvalidTag
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey, Ed25519PublicKey
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey, MLDSA65PublicKey
from cryptography.hazmat.primitives.ciphers.aead import AESGCM


SCHEMA = "router-release-v1"
MAX_MANIFEST = 256 * 1024
OVERHEAD = 12 + 16
SIGN = b"router-release-v1/signatures\0"
SEAL = b"router-release-v1/record\0"


@dataclass(frozen=True)
class Spec:
    quantization: dict
    max_bytes: int


@dataclass(frozen=True)
class Policy:
    owner: str
    consumer: str
    model: str
    generation: int
    components: dict[str, Spec]
    gate_component: str
    metric: str
    evaluation_id: str
    minimum_ppm: int
    minimum_trials: int
    # Optional narrower selection for this consumer. The default includes all named slots.
    selectable: tuple[str, ...] | None = None


@dataclass(frozen=True)
class Score:
    passed: int
    trials: int


class ReleaseError(ValueError):
    """Release construction or acceptance failed."""


def _require(ok, reason):
    if not ok:
        raise ReleaseError(reason)


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("ascii")


def _text(value):
    return type(value) is str and 1 <= len(value) <= 256 and value.isprintable()


def _integer(value, low=0, high=2**63-1):
    return type(value) is int and low <= value <= high


def _spec(value, depth=0):
    if depth > 8:
        return False
    if type(value) is dict:
        return bool(value) and all(_text(k) and _spec(v, depth+1) for k, v in value.items())
    if type(value) is list:
        return bool(value) and all(_spec(v, depth+1) for v in value)
    return _text(value) or _integer(value, -(2**63))


def _policy(p):
    _require(isinstance(p, Policy) and all(_text(s) for s in
             (p.owner, p.consumer, p.model, p.gate_component, p.metric, p.evaluation_id)),
             "Invalid identity or evaluation scope")
    _require(_integer(p.generation, 1) and _integer(p.minimum_trials, 1)
             and _integer(p.minimum_ppm, 0, 1_000_000), "Invalid version or quality threshold")
    _require(type(p.components) is dict and p.gate_component in p.components,
             "Missing measured component")
    for name, spec in p.components.items():
        _require(_text(name) and isinstance(spec, Spec) and _integer(spec.max_bytes, 1, 2**31-1)
                 and type(spec.quantization) is dict and _spec(spec.quantization),
                 "Invalid component specification")
    if p.selectable is not None:
        _require(type(p.selectable) is tuple and p.selectable
                 and all(_text(s) and s in p.components for s in p.selectable)
                 and len(set(p.selectable)) == len(p.selectable), "Invalid selection policy")
    # Snapshot nested dictionaries, lists and any tuple of selectable names.
    return json.loads(_json(asdict(p)))


def _context(policy, score):
    _require(type(score) is dict and set(score) == {"passed", "trials"}
             and _integer(score["trials"], policy["minimum_trials"])
             and _integer(score["passed"], 0, score["trials"]), "Invalid evaluation counts")
    _require(score["passed"] * 1_000_000 >= policy["minimum_ppm"] * score["trials"],
             "Quality threshold unmet")
    return {"schema": SCHEMA, "policy": policy, "score": score}


def _aad(context, name):
    return SEAL + sha256(_json(context)).digest() + _json(name)


def generate_signers():
    """Generate a temporary signing pair and its separately distributed trust pair."""
    private = Ed25519PrivateKey.generate(), MLDSA65PrivateKey.generate()
    return private, tuple(k.public_key() for k in private)


def _key_types(pair, left, right):
    _require(isinstance(pair, tuple) and len(pair) == 2 and isinstance(pair[0], left)
             and isinstance(pair[1], right), "Expected Ed25519 and ML-DSA-65 keys")


def publish(policy, components, score, signers):
    """Return signed manifest bytes, sealed records and secret keys as separate values."""
    pinned = _policy(policy)
    _key_types(signers, Ed25519PrivateKey, MLDSA65PrivateKey)
    _require(isinstance(score, Score), "Missing gate result")
    context = _context(pinned, asdict(score))
    specs = pinned["components"]
    _require(type(components) is dict and set(components) == set(specs), "Unexpected component set")
    records, keys, entries = {}, {}, {}
    for name, spec in specs.items():
        data = components[name]
        _require(type(data) is bytes and 0 < len(data) <= spec["max_bytes"], "Invalid component size")
        keys[name] = AESGCM.generate_key(bit_length=256)
        nonce = os.urandom(12)
        sealed = nonce + AESGCM(keys[name]).encrypt(nonce, data, _aad(context, name))
        records[name] = sealed
        entries[name] = {"bytes": len(data), "sealed_sha256": sha256(sealed).hexdigest()}
    body = {**context, "records": entries}
    message = SIGN + _json(body)
    ed, ml = (base64.b64encode(k.sign(message)).decode("ascii") for k in signers)
    manifest = _json({"body": body, "ed25519": ed, "ml_dsa_65": ml})
    _require(len(manifest) <= MAX_MANIFEST, "Manifest too large")
    return manifest, records, keys


def _verify(manifest, trusted):
    _key_types(trusted, Ed25519PublicKey, MLDSA65PublicKey)
    _require(type(manifest) is bytes and 0 < len(manifest) <= MAX_MANIFEST, "Invalid manifest size")
    try:
        envelope = json.loads(manifest.decode("ascii"))
        if (type(envelope) is not dict or set(envelope) != {"body", "ed25519", "ml_dsa_65"}
                or _json(envelope) != manifest):
            raise ValueError
        body = envelope["body"]
        message = SIGN + _json(body)
        for key, name, length in zip(trusted, ("ed25519", "ml_dsa_65"), (64, 3309)):
            sig = base64.b64decode(envelope[name], validate=True)
            if len(sig) != length:
                raise ValueError
            key.verify(sig, message)
    except (TypeError, ValueError, RecursionError, InvalidSignature) as exc:
        raise ReleaseError("Manifest or signature rejected") from exc
    _require(type(body) is dict and set(body) == {"schema", "policy", "score", "records"}
             and body["schema"] == SCHEMA, "Unsupported manifest")
    return body


def open_component(policy, name, manifest, record, key, trusted, *, minimum_generation):
    """Check an expected release and open only the named record using its own key."""
    pinned = _policy(policy)
    _require(_integer(minimum_generation, 1) and pinned["generation"] >= minimum_generation,
             "Release is below the independent generation floor")
    specs = pinned["components"]
    _require(_text(name) and name in (pinned["selectable"] or specs), "Unapproved selection")
    _require(type(record) is bytes and OVERHEAD < len(record) <= OVERHEAD + specs[name]["max_bytes"]
             and type(key) is bytes and len(key) == 32, "Invalid record or key size")
    body = _verify(manifest, trusted)
    _require(_json(body["policy"]) == _json(pinned), "Manifest disagrees with trusted policy")
    context = _context(pinned, body["score"])
    entries = body["records"]
    _require(type(entries) is dict and set(entries) == set(specs), "Unexpected record roster")
    for slot, row in entries.items():
        _require(type(row) is dict and set(row) == {"bytes", "sealed_sha256"}
                 and _integer(row["bytes"], 1, specs[slot]["max_bytes"])
                 and type(row["sealed_sha256"]) is str and len(row["sealed_sha256"]) == 64
                 and all(c in "0123456789abcdef" for c in row["sealed_sha256"]),
                 "Invalid record description")
    entry = entries[name]
    _require(len(record) == entry["bytes"] + OVERHEAD
             and sha256(record).hexdigest() == entry["sealed_sha256"], "Record mismatch")
    try:
        return AESGCM(key).decrypt(record[:12], record[12:], _aad(context, name))
    except InvalidTag as exc:
        raise ReleaseError("Record authentication failed") from exc


def main():
    policy = Policy(owner="demo", consumer="local", model="router-demo", generation=7,
                    components={"router": Spec({"format": "q1", "widths": [4, 6, 8, 6, 8, 4]}, 65536),
                                "vocab": Spec({"format": "raw"}, 4096)},
                    gate_component="router", metric="top1_agreement", evaluation_id="fixture-v1",
                    minimum_ppm=990000, minimum_trials=100, selectable=("router",))
    signers, trusted = generate_signers()
    inputs = {"router": b"synthetic router" * 64, "vocab": b"synthetic vocabulary"}
    # Illustrative fixture counts only. Integrations must supply their measured result.
    manifest, records, keys = publish(policy, inputs, Score(99, 100), signers)
    restored = open_component(policy, "router", manifest, records["router"], keys["router"],
                              trusted, minimum_generation=7)
    _require(restored == inputs["router"], "Round trip failed")
    print(json.dumps({"status": "verified", "selection": "router", "generation": 7,
                      "quality_source": "synthetic fixture", "manifest_bytes": len(manifest),
                      "sealed_component_bytes": len(records["router"]),
                      "restored_bytes": len(restored)}, sort_keys=True))


if __name__ == "__main__":
    main()
