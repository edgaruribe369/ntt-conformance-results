# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reissue eligible synthetic records under a 1% normalized gate policy."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import gates as g
import deployment
import package_demo as p
import router as r
import study


def run():
    folder = Path(__file__).resolve().parents[1]
    records = []
    ready = []
    for source in json.loads((folder/"scale.json").read_text()):
        seed = source["seed"]
        case = study.generate(seed, 256, 128, 8)
        margin, _, center = deployment.reference(case)
        row = dict(seed=seed, status="reference fails")
        records.append(row)
        if margin <= 0:
            continue
        table = study.menu(case)
        selected = case["selected"]
        plan = study.analyze(case, table, exhaustive=False)["bits"]
        drift = g.drift_table(case)
        row["initial"] = g.observe(case, plan, drift)
        # Freeze excluded rows. Retain only plans which are no cheaper in any
        # selected row. Membership remains true by nestedness.
        def options():
            allowed = [[b for b in r.BITS if b >= plan[i]] for i in selected]
            for v in product(*allowed):
                current = plan.copy()
                for i, b in zip(selected, v):
                    current[i] = b
                if g.passes(drift, current):
                    yield current
        best = min(options(), key=lambda x: (sum(x), x), default=None)
        uniform = next(([b]*256 for b in r.BITS
                        if r._passes(table, [b]*256) and g.passes(drift, [b]*256)), None)
        row["uniform_bytes"] = None if uniform is None else study.cost(case, uniform)
        row["status"] = "gate bound unresolved"
        if best is not None:
            if not r._passes(table, best):
                raise ArithmeticError("membership lost")
            row["guarded"] = g.observe(case, best, drift)
            row["promoted_rows"] = sum(a != b for a, b in zip(best, plan))
            ready.append((case, best, center, row))
        r._build.cache_clear()
    if not ready:
        return records
    capacity = max(study.cost(c, b) for c, b, _, _ in ready)
    signers = p.ed25519.Ed25519PrivateKey.generate(), p.mldsa.MLDSA65PrivateKey.generate()
    public = tuple(a.public_key() for a in signers)
    for case, bits, center, row in ready:
        context = sha256(b"synthetic/normalized-top8/25D<=1/v1/"+row["seed"].to_bytes(4, "big")).digest()
        key = p.AESGCM.generate_key(bit_length=256)
        packed = p.seal(case, bits, capacity, context, key, signers)
        widths, loaded, _ = p.open_approved(packed, p.binding(case), (256,128),
                                            capacity, context, key, public)
        if widths != bits or loaded != [
                [r._quant(r._units(v), b) for v in w] for w, b in zip(case["weights"], widths)]:
            raise ArithmeticError("weight mismatch")
        if not g.passes(g.drift_table(case), widths):
            raise ArithmeticError("violated gate limit")
        scores = [sum(a*b for a,b in zip(w,center)) for w in loaded]
        if sorted(sorted(range(256), key=scores.__getitem__, reverse=True)[:8]) != case["selected"]:
            raise ArithmeticError("unexpected top eight")
        row.update(status="loaded", record_bytes=len(packed), capacity=capacity)
        r._build.cache_clear()
    return records


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
