# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Freshly regenerate scale cases, certify, encrypt, sign and load in memory."""
import json
from hashlib import sha256
from pathlib import Path
import package_demo as p
import study
import router as r


def reference(case):
    center = [(r._units(x)+r._units(y))//2 for x, y in case["box"]]
    radius = r._units(case["box"][0][1])-center[0]
    w = [[r._units(x) for x in row] for row in case["weights"]]
    margins, safe = [], []
    for i in case["selected"]:
        for j in range(len(w)):
            if j in case["selected"]:
                continue
            diff = [u-v for u, v in zip(w[i], w[j])]
            nominal = sum(a*b for a, b in zip(diff, center))
            norm = sum(abs(x) for x in diff)
            margins.append(nominal-radius*norm)
            if norm:
                safe.append((nominal-1)//norm)
    return min(margins), min(safe), center


def experiment():
    scale = json.loads(Path(__file__).with_name("scale.json").read_text())
    cap = max(t["menu"]["payload"] for t in scale if t["menu"])
    signers = (p.ed25519.Ed25519PrivateKey.generate(), p.mldsa.MLDSA65PrivateKey.generate())
    public = tuple(k.public_key() for k in signers)
    results = []
    for trial in scale:
        seed = trial["seed"]
        c = study.generate(seed, 256, 128, 8)
        margin, safe, center = reference(c)
        row = dict(seed=seed, reference_margin_numerator=margin,
                   reference_safe_radius_units=safe, record_bytes=None)
        results.append(row)
        if margin <= 0:
            if trial["menu"] is not None:
                raise ArithmeticError("reference fails but a release was planned")
            continue
        plan = study.analyze(c, study.menu(c), exhaustive=False)
        if plan["payload"] != trial["menu"]["payload"]:
            raise ArithmeticError("saved plan size mismatch")
        ctx = sha256(b"local-scale/" + seed.to_bytes(4, "big")).digest()
        secret = p.AESGCM.generate_key(bit_length=256)
        record = p.seal(c, plan["bits"], cap, ctx, secret, signers)
        # The approved worker gets a trusted digest, dimensions and public capacity.
        # No weights or activations from the reference enter the decoding function.
        bits, loaded, _ = p.open_approved(record, p.binding(c), (256, 128), cap,
                                           ctx, secret, public)
        if bits != plan["bits"] or loaded != [
            [r._quant(r._units(w), b) for w in line] for line, b in zip(c["weights"], bits)
        ]:
            raise ArithmeticError("incorrect decoded rows")
        scores = [sum(u*v for u, v in zip(row_w, center)) for row_w in loaded]
        chosen = sorted(sorted(range(256), key=scores.__getitem__, reverse=True)[:8])
        if chosen != c["selected"]:
            raise ArithmeticError("unexpected experts at center")
        row.update(record_bytes=len(record), decoded_weights=256*128, top8_matches=True)
        r._build.cache_clear()
    return results


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
