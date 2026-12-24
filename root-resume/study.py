"""Reproduce measured-size archive and fixture replays without network calls."""
# SPDX-License-Identifier: MIT
import json
from itertools import combinations
from pathlib import Path
from resume import Chain, Window

DATA = json.loads(Path(__file__).with_name("input_sizes.json").read_text())
FILE_LIMIT = 512_000
ROTATIONS = 32


def standard(caps, *, reset=False):
    missing = Window(0,0,FILE_LIMIT,cost=1,reset=reset,name="missed")
    return [(Window(x,ROTATIONS,FILE_LIMIT),missing) for x in caps]


def witness(chain, calendar, disruptions, cache):
    failure = chain.failure(calendar,disruptions,cache)
    if failure is None:
        return None
    modes,states = failure
    return dict(disrupted=[i+1 for i,w in enumerate(modes) if w.cost],
                states=[dict(root=chain.root_index(b)+1,
                             partial=b-chain.floor(b,0)) for b in states])


def archive_replay(sizes):
    chain = Chain(sizes)
    caps = (16000,18000,21000,12000,24000,27000)
    results = {}
    for name, cal in [("retained",standard(caps)),("cleared",standard(caps,reset=True)),
                      ("swapped",standard(caps[:-2]+caps[-2:][::-1]))]:
        cache = chain.minimum_cache(cal,1)
        results[name] = dict(minimum_cache=cache,
                             one_byte_below=witness(chain,cal,1,cache-1) if cache else None)
    assert [x["minimum_cache"] for x in results.values()]==[172,787,0]
    return results


def order_sweep(sizes, budgets, number_low, number_high):
    chain = Chain(sizes)
    words = []
    for low in combinations(range(number_low+number_high),number_low):
        caps = [budgets[0] if i in low else budgets[1] for i in range(number_low+number_high)]
        words.append(tuple((w[0],) for w in standard(caps)))
    minima = [chain.minimum_cache(word,0) for word in words]
    if any(k is None for k in minima):
        raise AssertionError("capacity too small even with unrestricted prefix")
    threshold = max(minima)
    tested = sorted({0,128,256,512,768,threshold-1,threshold,1024})
    modes = [(Window(b,ROTATIONS,FILE_LIMIT),) for b in budgets]
    for k in tested:
        worst = chain.all_order_threshold(modes,(number_low,number_high),0,k)
        assert (worst==0)==(k>=threshold)
    return dict(total_orders=len(words),all_orders_minimum=threshold,
                worst_order=[x[0].payload for x in words[minima.index(threshold)]],
                completed_by_cache={k:sum(x<=k for x in minima) for k in tested})


def fixture():
    edges = {(a,b): size for a,b,size in DATA["mldsa65_edges"]}
    caps = (6000,17700,36100)*2
    rows = []
    for n in range(5):
        for stops in combinations(range(1,5),n):
            path = (0,*stops,5)
            sizes = [edges[a,b] for a,b in zip(path,path[1:])]
            chain = Chain(sizes)
            rows.append(dict(path=path,bytes=sum(sizes),sizes=sizes,
                             cache=chain.minimum_cache(standard(caps),1),
                             cache_with_reset=chain.minimum_cache(standard(caps,reset=True),1)))
    frontier = []
    for budget in sorted({r["cache"] for r in rows if r["cache"] is not None}):
        best = min((r for r in rows if r["cache"] is not None and r["cache"]<=budget),
                   key=lambda r:(r["bytes"],r["path"]))
        if not frontier or best!=frontier[-1]:
            frontier.append(best)
    assert [(r["cache"],r["bytes"]) for r in frontier]==[(0,59476),(174,44737),
                                                         (388,42242),(602,36702)]
    return dict(calendar=caps,individual=rows,frontier=frontier)


def margins(archive):
    production = Chain(archive)
    direct = Chain([36702])
    rows = []
    for reserve in (0,64,128,256,512,1024,2048):
        table = []
        for chain,caps in ((production,(16000,18000,21000,12000,24000,27000)),
                           (direct,(6000,17700,36100)*2)):
            reduced = [max(0,b-reserve) for b in caps]
            table.append([chain.minimum_cache(standard(reduced,reset=clear),1)
                          for clear in (False,True)])
        rows.append(dict(reserve=reserve,archive=table[0],fixture_direct=table[1]))
    assert rows[-2]["archive"] == [4917,None]
    return rows


def run():
    archive = [size for _,size in DATA["archive"]]
    staging = [size for _,size,_ in DATA["staging_classical"][1:]]
    real = archive_replay(archive)
    prod_orders = order_sweep(archive,(7000,17000),4,4)
    stage_orders = order_sweep(staging,(5300,8500),5,5)
    assert prod_orders["all_orders_minimum"]==1021
    assert stage_orders["all_orders_minimum"]==922
    return dict(production_outage=real,production_orders=prod_orders,
                staging_orders=stage_orders,signed_fixture=fixture(),payload_reserve=margins(archive))


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
