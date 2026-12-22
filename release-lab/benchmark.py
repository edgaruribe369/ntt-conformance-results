# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Regenerate synthetic streams, compare paired scanners and check signed re-use."""
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
import argparse
import json
import platform
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter_ns
import cryptography
import numpy as np
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
from independent.generate import generate
from independent.reference import compute
from release_gate import (canonical, layout, measure, histogram, sign, verify, check,
                          assess, HEADER, UNIT, parse, HASHES)


def pins(root):
    """Set up test data independently of the timer. No deployed model is involved."""
    out = {k:sha256(("fixture:"+k).encode()).hexdigest() for k in HASHES}
    for k in ("roster","reference","candidate"):
        h = sha256()
        with (root/(k+(".json" if k=="roster" else ".u32"))).open("rb") as f:
            for b in iter(lambda:f.read(1048576),b""):
                h.update(b)
        out[k] = h.hexdigest()
    out.update(generation=1,evaluation_id="synthetic-cluster-v1",tokenizer_id="synthetic-u32-v1")
    return out


def whole(root, expected):
    sizes = layout(root, expected)
    n = sum(sizes)
    a = (root/"reference.u32").read_bytes()
    b = (root/"candidate.u32").read_bytes()
    check(len(a)==len(b)==n*4)
    check(sha256(a).hexdigest()==expected["reference"] and sha256(b).hexdigest()==expected["candidate"])
    return vector(a,b,sizes)


def vector(a,b,sizes):
    starts = np.fromiter(accumulate(sizes,initial=0),dtype=np.int64)[:-1]
    delta = np.frombuffer(a,"<u4")!=np.frombuffer(b,"<u4")
    return histogram(sizes,np.add.reduceat(delta, starts, dtype=np.int64).tolist())


def timed(fn):
    start = perf_counter_ns()
    obj = fn()
    return perf_counter_ns()-start, obj


def run(blocks, count, parent):
    with TemporaryDirectory(dir=parent) as tmp:
        path = Path(tmp)/"data"
        truth = generate(path,blocks)
        scope = pins(path)
        # Separate full pass on a scalar reference. It also warms filesystem caches.
        reference_ns, expected = timed(lambda:compute(path))
        modes = {"bounded":lambda:measure(path,scope),"whole":lambda:whole(path,scope)}
        calls = []
        profile = None
        for i in range(-1,count):
            times = {}
            for name in (("bounded","whole") if i%2==0 else ("whole","bounded")):
                times[name], result = timed(modes[name])
                check(result==profile if profile is not None else True)
                profile = result
                check(assess(result)==expected)
            calls.append(times)
        first = calls.pop(0)
        ratios = [x["whole"]/x["bounded"] for x in calls]
        keys = (Ed25519PrivateKey.generate(),MLDSA65PrivateKey.generate())
        trust = tuple(k.public_key() for k in keys)
        receipts = []
        for i in range(17):
            encode_ns, data = timed(lambda:sign(profile,scope,keys))
            verify_ns, got = timed(lambda:verify(data,scope,trust))
            check(got == profile)
            query_ns, scores = timed(lambda:[assess(got,t) for t in (980000,990000,995000,1000000)])
            check(scores[1]==expected)
            receipts.append([encode_ns,verify_ns,query_ns])
        # Strong compute-only baseline excludes all I/O, parsing, signatures and hashes.
        sizes = layout(path,scope)
        a,b = ((path/f"{name}.u32").read_bytes() for name in ("reference","candidate"))
        memory_times = []
        for _ in range(5):
            ns, result = timed(lambda:vector(a,b,sizes))
            check(result==profile)
            memory_times.append(ns)
        # Size comparator keeps ordered counts for each example (uint32 here) and one
        # signature pair, under the same schema+scope envelope and a fixed shared roster.
        check(max(sizes)<2**32)
        ordered_header = len(canonical(dict(schema=1,scope=scope))) + HEADER
        return dict(**truth, roster_bytes=(path/"roster.json").stat().st_size,verified=expected,
                    first_call_ns=first,paired_ns=calls,median_whole_over_bounded=median(ratios),
                    bounded_faster=sum(r>1 for r in ratios),reference_once_ns=reference_ns,
                    compute_only_ns=memory_times,sign_verify_four_queries_ns=receipts,
                    signed_bytes=len(data),signed_ordered_u32_size_model=ordered_header+4*len(sizes),
                    classes=len(profile["classes"]),bins=len(profile["bins"]))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--blocks",nargs="+",type=int,default=[1,8,64])
    ap.add_argument("--pairs",type=int,default=10)
    ap.add_argument("--temp",type=Path)
    args = ap.parse_args()
    check(2<=args.pairs<=100 and all(1<=x<=1024 for x in args.blocks))
    rows = [run(n,args.pairs,args.temp) for n in args.blocks]
    print(json.dumps(dict(python=platform.python_version(),os=platform.system(),
                          machine=platform.machine(),numpy=np.__version__,crypto=cryptography.__version__,
                          chunk=UNIT,cases=rows),indent=2))
