"""Edgar Uribe. Offline packaging comparison for synthetic router records."""
import hashlib
import json
import os
import platform
from statistics import median, quantiles
import struct
from time import perf_counter_ns

import cryptography
from cryptography.exceptions import InvalidSignature, InvalidTag
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

CAPACITY, HEADER, TRIALS = 26240, 288, 17
ED_SIZE, ML_SIZE = 64, 3309
PAIR = ED_SIZE + ML_SIZE
MODES = ("component", "index")


def require(value):
    if not value:
        raise ValueError("Context, framing, or record mismatch")


def digest(data):
    return hashlib.sha256(data).digest()


def u16(number):
    return struct.pack(">H", number)


def context(release):
    # All fields are fixed local fixtures. The caller supplies the expected version.
    return digest(json.dumps(["router-demo-v1", "owner-A", "policy-A", "consumer-A",
                              release, "key-generation-A", "Ed25519+ML-DSA-65/AES-256-GCM"],
                             separators=(",", ":"), ensure_ascii=True).encode("ascii"))


def aad(ctx, n, slot):
    require(len(ctx) == 32 and 0 <= slot < n <= 65535)
    return b"RTE1" + ctx + u16(n) + u16(slot)


def make_records(ctx, n):
    records, keys, plaintext = {}, {}, {}
    for slot in range(n):
        binding = aad(ctx, n, slot)
        plaintext[slot] = binding.ljust(HEADER, b"\0") + bytes([slot % 256]) * CAPACITY
        keys[slot] = AESGCM.generate_key(bit_length=256)
        nonce = os.urandom(12)
        records[slot] = nonce + AESGCM(keys[slot]).encrypt(nonce, plaintext[slot], binding)
        require(len(records[slot]) == 12 + HEADER + CAPACITY + 16)
    return records, keys, plaintext


def dual_sign(sk, message):
    ed, ml = (key.sign(message) for key in sk)
    require((len(ed), len(ml)) == (ED_SIZE, ML_SIZE))
    return ed + ml


def dual_verify(pk, signatures, message):
    require(len(signatures) == PAIR)
    pk[0].verify(signatures[:ED_SIZE], message)
    pk[1].verify(signatures[ED_SIZE:], message)


def package(mode, ctx, records, sk):
    n = len(records)
    if mode == "component":
        return {s: dual_sign(sk, b"SIG1" + aad(ctx, n, s) + records[s]) for s in range(n)}
    require(mode == "index")
    index = b"IDX1" + ctx + u16(n) + b"".join(digest(records[s]) for s in range(n))
    return index + dual_sign(sk, index)


def load(mode, ctx, n, slots, records, keys, evidence, pk):
    """Authenticate all selected records, then open them. No prior verdicts."""
    require(slots and len(slots) == len(set(slots)))
    require(set(slots) == set(records) == set(keys))
    bindings = {s: aad(ctx, n, s) for s in slots}
    if mode == "index":
        prefix = b"IDX1" + ctx + u16(n)
        require(len(evidence) == len(prefix) + 32 * n + PAIR)
        index = evidence[:-PAIR]
        dual_verify(pk, evidence[-PAIR:], index)
        require(index.startswith(prefix))
        for s in slots:
            offset = len(prefix) + 32 * s
            require(digest(records[s]) == index[offset:offset+32])
    else:
        require(mode == "component" and set(evidence) == set(slots))
        for s in slots:
            dual_verify(pk, evidence[s], b"SIG1" + bindings[s] + records[s])
    result = []
    for s in slots:
        record = records[s]
        require(len(record) == 12 + HEADER + CAPACITY + 16)
        data = AESGCM(keys[s]).decrypt(record[:12], record[12:], bindings[s])
        require(data[:HEADER] == bindings[s].ljust(HEADER, b"\0"))
        result.append(data)
    return tuple(result)


def reject(exception, *args):
    try:
        load(*args)
    except exception:
        return
    raise AssertionError("Unexpected acceptance in a functional control")


def controls(ctx, n, records, keys, packages, pk):
    slots = tuple(range(n))
    other_ed = Ed25519PrivateKey.generate().public_key()
    other_ml = MLDSA65PrivateKey.generate().public_key()
    for mode in MODES:
        proof = packages[mode]
        args = (mode, ctx, n, slots, records, keys, proof)
        reject(InvalidSignature, *args, (other_ed, pk[1]))
        reject(InvalidSignature, *args, (pk[0], other_ml))
        reject((ValueError, InvalidSignature), mode, context(2), *args[2:], pk)
        reject(InvalidTag, mode, ctx, n, slots, records,
               {**keys, 0: AESGCM.generate_key(bit_length=256)}, proof, pk)
        reject(ValueError, mode, ctx, n, slots + (0,), records, keys, proof, pk)
        if n > 1:
            swapped = {**records, 0: records[1], 1: records[0]}
            reject((ValueError, InvalidSignature), mode, ctx, n, slots, swapped, keys, proof, pk)
    reject(ValueError, "index", ctx, n, slots, records, keys, packages["index"][:-1], pk)


def paired(functions, validate):
    samples = []
    for trial in range(TRIALS):
        row = {}
        for mode in (MODES if trial % 2 == 0 else MODES[::-1]):
            start = perf_counter_ns()
            output = functions[mode]()
            row[mode] = perf_counter_ns() - start
            validate(mode, output)
            del output
        samples.append(row)
    pct = [100 * (1 - r["index"] / r["component"]) for r in samples]
    return {"median_ns": {mode: median(row[mode] for row in samples) for mode in MODES},
            "index_faster": sum(x > 0 for x in pct),
            "index_pct_saved_q1_median_q3": [round(v, 3) for v in
                                           quantiles(pct, n=4, method="inclusive")],
            "paired_elapsed_ns": samples}


def run(n, sk, pk):
    ctx = context(1)
    records, keys, expected = make_records(ctx, n)
    packages = {m: package(m, ctx, records, sk) for m in MODES}
    controls(ctx, n, records, keys, packages, pk)
    all_slots = tuple(range(n))
    index_size = len(packages["index"]) - PAIR
    require(index_size == 38 + n * 32)

    def check_package(mode, proof):
        restored = load(mode, ctx, n, all_slots, records, keys, proof, pk)
        require(restored == tuple(expected.values()))

    for mode in MODES:
        check_package(mode, packages[mode])
    signing = paired({m: (lambda mode=m: package(mode, ctx, records, sk)) for m in MODES},
                     check_package)
    results = {"components": n, "index_bytes_before_signatures": index_size,
               "signature_pairs_created": {"component": n, "index": 1},
               "sealing_operations_shared": n, "package_after_sealing": signing, "loads": {}}
    for name, slots in (("full", all_slots), ("one", (n-1,))):
        subset = {s: records[s] for s in slots}
        subset_keys = {s: keys[s] for s in slots}
        proofs = {"component": {s: packages["component"][s] for s in slots},
                  "index": packages["index"]}
        size = sum(map(len, subset.values()))
        wire = {"component": size + sum(map(len, proofs["component"].values())),
                "index": size + len(proofs["index"])}
        require(wire["component"] - wire["index"] == (len(slots)-1) * PAIR - index_size)
        wanted = tuple(expected[s] for s in slots)

        def check_read(mode, data):
            require(data == wanted)

        def read(mode):
            return load(mode, ctx, n, slots, subset, subset_keys, proofs[mode], pk)

        for m in MODES:
            check_read(m, read(m))
        measure = paired({m: (lambda mode=m: read(mode)) for m in MODES}, check_read)
        results["loads"][name] = {
            "slots": list(slots), "wire_bytes": wire,
            "bytes_saved": wire["component"] - wire["index"],
            "verification_calls_each_algorithm": {"component": len(slots), "index": 1},
            "explicit_record_sha256_calls": {"component": 0, "index": len(slots)},
            "aes_gcm_opens_each_method": len(slots), "timing": measure}
    return results


def main():
    sk = Ed25519PrivateKey.generate(), MLDSA65PrivateKey.generate()
    pk = tuple(k.public_key() for k in sk)
    results = [run(n, sk, pk) for n in (1, 2, 4, 8, 16)]
    print(json.dumps({
        "python": platform.python_version(), "cryptography": cryptography.__version__,
        "system": platform.system(), "machine": platform.machine(),
        "trials_per_pair": TRIALS, "first_method_even_zero_based_trials": "component",
        "record_bytes": {"header": HEADER, "placeholder": CAPACITY, "nonce": 12, "tag": 16,
                         "sealed": HEADER + CAPACITY + 28},
        "signature_bytes": {"Ed25519": ED_SIZE, "ML-DSA-65": ML_SIZE},
        "controls": "passed", "results": results}, indent=2))


if __name__ == "__main__":
    main()
