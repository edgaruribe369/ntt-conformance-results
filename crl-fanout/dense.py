"""Recompute ML-DSA-65 allocations using every historical base."""
# SPDX-License-Identifier: MIT
from study import SOURCES,DictReader,product,json,optimize,value


def grid(source):
    alg="ML-DSA-65"
    with open("measurements/"+source+".csv") as f:
        table = {int(r["base"]):int(r["der_bytes"]) for r in DictReader(f)
                 if r["number"]=="256" and r["algorithm"]==alg}
    bases = list(range(120,256))
    weights = [1]*136
    if source=="thawte":
        # A higher priced candidate with two earlier cheaper substitutes.
        assert table[126]==table[127]<table[128]
        bases.remove(128)
        weights[7] += weights.pop(8)
    return bases,[table[j] for j in bases],weights,table[0]


def run():
    rows = []
    for src in SOURCES:
        bases,sizes,w,full=grid(src)
        for cache,price in product((0,34),(1,4,16)):
            for fail in (False,True):
                score,ix=optimize(sizes,w,full,6,cache,price,fail)
                assert score==value(sizes,w,full,ix,cache,price,fail)
                if not fail:
                    after=value(sizes,w,full,ix,cache,price,True)
                else:
                    assert score>=after
                rows.append(dict(source=src,algorithm="ML-DSA-65",cache=cache,price=price,
                    fail=fail,full=full,bases=[bases[i] for i in ix],score=score,
                    nominal_after_failure=after,baseline=136*full))
    return rows


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
