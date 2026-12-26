"""Model signed object bytes. The full object is always available."""
# SPDX-License-Identifier: MIT
from csv import DictReader
from itertools import product
import json
from planner import optimize,value

SOURCES = ("thawte","incommon","symantec")
ALGS = ("Ed25519","ML-DSA-44","ML-DSA-65","ML-DSA-87")
BASES = tuple(range(120,256,8))


def read(source,alg):
    with open("measurements/"+source+".csv") as f:
        table = {int(r["base"]):int(r["der_bytes"]) for r in DictReader(f)
                 if r["number"]=="256" and r["algorithm"]==alg}
    return [table[j] for j in BASES],table[0]


def run():
    rows = []
    w = [8]*len(BASES)
    for src,alg in product(SOURCES,ALGS):
        sizes,full=read(src,alg)
        for cache,price in product((0,34),(1,4,16)):
            for fail in (False,True):
                score,ix=optimize(sizes,w,full,6,cache,price,fail)
                assert score==value(sizes,w,full,ix,cache,price,fail)
                if not fail:
                    after=value(sizes,w,full,ix,cache,price,True)
                else:
                    assert score>=after
                rows.append(dict(source=src,algorithm=alg,cache=cache,price=price,
                    fail=fail,full=full,bases=[BASES[i] for i in ix],score=score,
                    nominal_after_failure=after,baseline=136*full))
    return rows


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
