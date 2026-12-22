# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline evaluation of paired uint32 predictions, with optional signed summaries."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import accumulate
import json
import os
from pathlib import Path
import re
import sys

PPM = 1_000_000
DOMAIN = b"prediction-profile/1\x00Ed25519+ML-DSA-65\x00"
HEADER = 64 + 3309
MAX_BYTES = 64 * 1024 * 1024
UNIT = 262144
HASHES = ("reference_model", "candidate_model", "protocol", "roster", "reference", "candidate")
FIELDS = set(HASHES) | {"generation", "evaluation_id", "tokenizer_id"}


def check(condition):
    if not condition:
        raise ValueError("invalid release input")


def uint(n, lo=0, hi=2**63-1):
    return type(n) is int and lo <= n <= hi


def label(s):
    return type(s) is str and 1 <= len(s) <= 256 and s.isprintable() and s.strip() == s


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("ascii")


def parse(data):
    def unique(pairs):
        d = dict(pairs)
        check(len(d) == len(pairs))
        return d
    return json.loads(data.decode("utf-8"), object_pairs_hook=unique)


def read_limit(path, limit=MAX_BYTES):
    with Path(path).open("rb") as f:
        b = f.read(limit+1)
    check(0 < len(b) <= limit)
    return b


def scope_ok(x):
    check(type(x) is dict and set(x) == FIELDS and uint(x["generation"], 1))
    check(label(x["evaluation_id"]) and label(x["tokenizer_id"]))
    for key in HASHES:
        check(type(x[key]) is str and re.fullmatch("[a-f0-9]{64}", x[key]) is not None)


def layout(root, expected):
    scope_ok(expected)
    data = read_limit(root/"roster.json")
    check(sha256(data).hexdigest() == expected["roster"])
    obj = parse(data)
    check(type(obj) is dict and set(obj) == {"evaluation_id", "tokenizer_id", "examples"})
    check(all(obj[k] == expected[k] for k in ("evaluation_id", "tokenizer_id")))
    check(type(obj["examples"]) is list and obj["examples"])
    prev = ""
    sizes = []
    for row in obj["examples"]:
        check(type(row) is list and len(row) == 2)
        name, size = row
        check(label(name) and prev < name and uint(size, 1, 2**40))
        sizes.append(size)
        prev = name
    check(sum(sizes) < 2**60)
    return sizes


def histogram(sizes, changes):
    """Integer arithmetic retains the answer for every whole-ppm cutoff."""
    check(len(sizes) == len(changes) and len(sizes) > 0)
    bins = Counter()
    classes = Counter()
    for n, m in zip(sizes, changes):
        check(uint(n, 1) and uint(m, 0, n))
        bins[PPM*(n-m)//n] += 1
        classes[n,m] += 1
    return {"trials": sum(sizes), "mismatches": sum(changes), "examples": len(sizes),
            "classes": [[n,m,classes[n,m]] for n,m in sorted(classes)],
            "bins": [[u, bins[u]] for u in sorted(bins)]}


def valid_profile(s):
    check(type(s) is dict and set(s)=={"trials","mismatches","examples","bins","classes"})
    n = s["trials"]
    check(uint(n,1,2**60-1) and uint(s["mismatches"],0,n) and uint(s["examples"],1,n))
    check(type(s["classes"]) is list and 0 < len(s["classes"]) <= s["examples"])
    check(type(s["bins"]) is list and 0 < len(s["bins"]) <= min(PPM+1,s["examples"]))
    totals, mismatches, examples = 0, 0, 0
    bins = Counter()
    last = (0,0)
    for entry in s["classes"]:
        check(type(entry) is list and len(entry)==3)
        size, flips, count = entry
        check(uint(size,1,min(n,2**40)) and uint(flips,0,size) and uint(count,1,s["examples"]))
        check((size,flips)>last)
        last = size,flips
        totals += size*count
        mismatches += flips*count
        examples += count
        bins[PPM*(size-flips)//size] += count
    check((totals,mismatches,examples)==(n,s["mismatches"],s["examples"]))
    check(canonical(s["bins"])==canonical([[v,bins[v]] for v in sorted(bins)]))


def assess(s, minimum_ppm=990000, minimum_trials=4096, policy="overall"):
    valid_profile(s)
    check(uint(minimum_ppm,0,PPM) and uint(minimum_trials,1))
    check(policy in ("overall", "every-example"))
    n, m, e = s["trials"], s["mismatches"], s["examples"]
    below = sum(num for level,num in s["bins"] if level < minimum_ppm)
    affected = sum(num for level,num in s["bins"] if level < PPM)
    required = (n*minimum_ppm + PPM-1)//PPM
    meets = (n-m >= required) if policy == "overall" else below == 0
    return dict(minimum_ppm=minimum_ppm, trials=n, examples=e, mismatches=m,
                examples_with_mismatches=affected, examples_below_target=below,
                worst_floor_ppm=s["bins"][0][0], global_floor_ppm=(n-m)*PPM//n,
                passed=n-m, required=required,
                decision="INSUFFICIENT" if n < minimum_trials else "MEETS" if meets else "BELOW")


def packed(root, sizes, expected, chunk=UNIT, *, pool=None):
    """Read each opaque token buffer once. Publish nothing until both hashes match."""
    import numpy as np
    check(uint(chunk,1,2**24))
    ends = np.fromiter(accumulate(sizes), dtype=np.int64)
    n = int(ends[-1])
    counts = np.zeros(len(sizes),dtype=np.int64)
    ha, hb = sha256(), sha256()
    i = 0
    with (root/"reference.u32").open("rb") as a, (root/"candidate.u32").open("rb") as b:
        check(not os.path.sameopenfile(a.fileno(), b.fileno()))
        for offset in range(0, n, chunk):
            size = min(n-offset,chunk)
            left, right = a.read(size*4), b.read(size*4)
            check(len(left)==len(right)==size*4)
            future = None
            if pool is not None:
                future = pool.submit(ha.update,left)
            else:
                ha.update(left)
            hb.update(right)
            diff = np.frombuffer(left,"<u4") != np.frombuffer(right,"<u4")
            # Every start within this chunk owns a segment up to the next start.
            last = int(ends.searchsorted(offset+size,side="left"))
            starts = np.empty(last-i+1,dtype=np.int64)
            starts[0] = 0
            starts[1:] = ends[i:last]-offset
            counts[i:last+1] += np.add.reduceat(diff,starts,dtype=np.int64)
            i = last + int(ends[last] == offset+size)
            if future is not None:
                future.result()
        check(i == len(sizes) and not a.read(1) and not b.read(1))
    check(ha.hexdigest() == expected["reference"] and hb.hexdigest() == expected["candidate"])
    return histogram(sizes,counts.tolist())


def measure(directory, expected, chunk=UNIT, *, parallel=False):
    root = Path(directory)
    scope = parse(canonical(expected))
    sizes = layout(root,scope)
    if parallel:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=1) as pool:
            return packed(root,sizes,scope,chunk,pool=pool)
    return packed(root,sizes,scope,chunk)


def sign(profile, scope, keys):
    """Issuer API. Keep private-key handling in the trusted calling service."""
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
    from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
    ed, ml = keys
    check(isinstance(ed, Ed25519PrivateKey) and isinstance(ml, MLDSA65PrivateKey))
    body = canonical(dict(schema=1, scope=scope, profile=profile))
    check(len(body) <= MAX_BYTES)
    snapshot = parse(body)
    valid_profile(snapshot["profile"])
    scope_ok(snapshot["scope"])
    msg = DOMAIN + body
    return ed.sign(msg) + ml.sign(msg) + body


def verify(envelope, expected, keys):
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PublicKey
    from cryptography.exceptions import InvalidSignature
    ed, ml = keys
    check(isinstance(ed, Ed25519PublicKey) and isinstance(ml, MLDSA65PublicKey))
    check(type(envelope) is bytes and HEADER < len(envelope) <= HEADER+MAX_BYTES)
    body = envelope[HEADER:]
    try:
        ed.verify(envelope[:64], DOMAIN+body)
        ml.verify(envelope[64:HEADER], DOMAIN+body)
    except InvalidSignature as exc:
        raise ValueError("signature rejected") from exc
    scope_ok(expected)
    obj = parse(body)
    check(type(obj) is dict and set(obj)=={"schema","scope","profile"} and canonical(obj)==body)
    check(uint(obj["schema"],1,1) and canonical(obj["scope"])==canonical(expected))
    valid_profile(obj["profile"])
    return obj["profile"]


def demo():
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
    from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
    keys = (Ed25519PrivateKey.generate(), MLDSA65PrivateKey.generate())
    fixture = {k:sha256(k.encode()).hexdigest() for k in HASHES}
    fixture.update(evaluation_id="demo", tokenizer_id="demo",generation=1)
    data = sign(histogram([192]*96,[2]+[0]*95),fixture,keys)
    restored = verify(data,fixture,tuple(k.public_key() for k in keys))
    return restored


class Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError


def main():
    try:
        ap = Parser(description=__doc__, allow_abbrev=False)
        ap.add_argument("mode",choices=("measure","verify","demo"))
        ap.add_argument("--directory",type=Path)
        ap.add_argument("--parallel",action="store_true",help="Use an extra hash worker for measure")
        ap.add_argument("--expected",type=Path)
        ap.add_argument("--receipt",type=Path)
        ap.add_argument("--ed-public",type=Path)
        ap.add_argument("--ml-public",type=Path)
        ap.add_argument("--minimum-ppm",type=int,default=990000)
        ap.add_argument("--minimum-trials",type=int,default=4096)
        ap.add_argument("--policy",choices=("overall","every-example"),required=True)
        args = ap.parse_args()
        check(not args.parallel or args.mode=="measure")
        pins = (args.receipt,args.ed_public,args.ml_public)
        if args.mode=="demo":
            check(not any(pins) and not args.directory and not args.expected)
            result = demo()
        else:
            check(args.expected is not None)
            expected = parse(read_limit(args.expected,65536))
            if args.mode=="measure":
                check(args.directory and not any(pins))
                result = measure(args.directory,expected,parallel=args.parallel)
            else:
                from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
                from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PublicKey
                check(all(pins) and not args.directory)
                keys = (Ed25519PublicKey.from_public_bytes(read_limit(args.ed_public,32)),
                        MLDSA65PublicKey.from_public_bytes(read_limit(args.ml_public,1952)))
                result = verify(read_limit(args.receipt,MAX_BYTES+HEADER),expected,keys)
        score = assess(result,args.minimum_ppm,args.minimum_trials,args.policy)
        score.update(policy=args.policy,mode=args.mode,minimum_trials=args.minimum_trials)
    except (OSError,ValueError,TypeError,OverflowError,RecursionError,KeyError):
        score={"decision":"INVALID"}
    print(json.dumps(score,sort_keys=True))
    return {"MEETS":0,"BELOW":1,"INVALID":2,"INSUFFICIENT":3}[score["decision"]]


if __name__ == "__main__":
    sys.exit(main())
