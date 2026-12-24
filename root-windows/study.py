"""Reproduce the examples using recorded file sizes and modeled windows."""
# SPDX-License-Identifier: MIT
from itertools import combinations
from json import dumps, loads
from pathlib import Path
from windows import Chain, Window

DATA = loads(Path(__file__).with_name("input_sizes.json").read_text())
FILE_CAP = 512_000
ROTATIONS = 32
MISSED = Window(0, 0, FILE_CAP, 1, "missed")


def calendar(capacities):
    return [(Window(cap, ROTATIONS, FILE_CAP), MISSED) for cap in capacities]


def trace(chain, capacities, *, initial=0, missed=None):
    states = [initial]
    for i, cap in enumerate(capacities):
        window = MISSED if i == missed else Window(cap, ROTATIONS, FILE_CAP)
        states.append(chain.advance(states[-1], window))
    return states


def uniform_minimum(chain, windows):
    left, right = 0, chain.prefix[-1]
    while left < right:
        budget = (left + right) // 2
        if trace(chain, [budget] * windows)[-1] == len(chain.sizes):
            right = budget
        else:
            left = budget + 1
    return left


def historical():
    chain = Chain(n for _, n in DATA["archive"])
    assert chain.prefix[-1] == 85500
    first = [16000, 18000, 21000, 12000, 24000, 27000]
    second = first[:-2] + first[-2:][::-1]
    out = {"total_bytes": chain.prefix[-1]}
    for name, caps in [("original",first),("swapped",second)]:
        earliest = chain.requirements(calendar(caps), 1)[0][1]
        out[name] = {
            "payload_bytes": caps,
            "nominal": [x+1 for x in trace(chain,caps)],
            "one_outage_final_versions": [trace(chain,caps,missed=i)[-1]+1
                                          for i in range(len(caps))],
            "earliest_guaranteed_start_version": earliest+1,
            "smallest_retained_payload": sum(caps)-max(caps)
        }
    histogram = [0]*len(chain.prefix)
    for low_slots in combinations(range(8), 4):
        caps = [7000 if i in low_slots else 17000 for i in range(8)]
        histogram[trace(chain,caps)[-1]] += 1
    out["order_histogram"] = {i+1:n for i,n in enumerate(histogram) if n}
    out["min_uniform_11_available"] = uniform_minimum(chain, 11)
    assert out["original"]["one_outage_final_versions"] == [15,15,15,16,16,16]
    assert out["original"]["earliest_guaranteed_start_version"] == 3
    assert out["swapped"]["earliest_guaranteed_start_version"] == 1
    assert out["order_histogram"][16] == 29
    assert out["min_uniform_11_available"] == 11120
    return out


def classical_staging():
    rows = DATA["staging_classical"]
    chain = Chain(size for version,size,expiry in rows[1:])
    histogram = [0]*16
    for low_slots in combinations(range(10),5):
        caps = [5300 if i in low_slots else 8500 for i in range(10)]
        histogram[trace(chain,caps)[-1]] += 1
    expiry_eligible = sum(count for (_,_,expiry),count in zip(rows,histogram,strict=True)
                          if expiry > "2026-12-24T00:00:00Z")
    assert chain.prefix[-1] == 57233
    assert histogram[15] == 48 and expiry_eligible == 213
    return {"bytes":chain.prefix[-1],"order_histogram":
            {i+1:n for i,n in enumerate(histogram) if n},"expiry_eligible":expiry_eligible}


def fixture():
    edges = {(a,b): size for a,b,size in DATA["mldsa65_edges"]}
    slots = (6000, 17700, 36100) * 2
    options = []
    for n in range(5):
        for inner in combinations(range(1,5), n):
            stages = (0,*inner,5)
            sizes = [edges[k] for k in zip(stages,stages[1:])]
            chain = Chain(sizes)
            needed = chain.requirements(calendar(slots),1)[0][1]
            example = chain.witness(calendar(slots),1,0)
            options.append({
                "stages": stages, "sizes": sizes, "total": sum(sizes), "peak": max(sizes),
                "guaranteed": needed==0,
                "failing_outages":[i+1 for i,m in enumerate(example[0]) if m.cost] if example else [],
                "all_single_outage_endpoints":[stages[trace(chain,slots,missed=i)[-1]]
                                               for i in range(len(slots))]
            })
    winners = [r for r in options if r["guaranteed"]]
    assert [r["stages"] for r in winners] == [(0,1,3,5)]
    return {"payload_bytes":slots, "outage_budget":1, "candidates":options}


if __name__ == "__main__":
    print(dumps({"archive":historical(), "classical_staging":classical_staging(),
                       "fixture":fixture()},indent=2))
