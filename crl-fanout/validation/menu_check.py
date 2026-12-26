"""Independently enumerate all menus on the archived measurements.

Run from the project root: python3 -B validation/menu_check.py .
Uses only the standard library. No calls to the optimization code.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import combinations, product
import json
from csv import DictReader
from pathlib import Path
import sys

LABELS = ('thawte','incommon','symantec')
ALGORITHMS = ('Ed25519','ML-DSA-44','ML-DSA-65','ML-DSA-87')
BASES = tuple(range(120,256,8))
BUDGETS = (0,34)
PRICES = (1,4,16)


def objects(folder,source,algorithm):
    table = {}
    with (folder/'measurements'/f'{source}.csv').open(newline='') as stream:
        for row in DictReader(stream):
            if row['algorithm']!=algorithm or int(row['number'])!=256:
                continue
            base = int(row['base'])
            assert row['kind']==('delta' if base else 'full')
            assert base not in table and int(row['der_bytes'])>0
            table[base] = int(row['der_bytes'])
    return table[0], {b:table[b] for b in BASES}


def all_menus(full,costs):
    # One client at every complete version 120..255, equivalent at these
    # candidate bases to 17 equal cohorts of eight. Calculate minimum
    # downloads from explicit client and object pairs, then sum the
    # smallest 136-B savings, independently of cache order.
    clients = range(120,256)
    singles = {b:tuple(max(0,full-size) if b<=i else 0 for i in clients)
               for b,size in costs.items()}
    menus = [c for k in range(7) for c in combinations(BASES,k)]
    totals = {}
    for menu in menus:
        if menu:
            gains = sorted(map(max,zip(*(singles[b] for b in menu))))
            totals[menu] = tuple(sum(gains[:len(clients)-B]) for B in BUDGETS)
        else:
            totals[menu] = (0,0)
    for menu in menus:
        publication = sum(costs[b] for b in menu)
        remaining = [menu] + [menu[:r]+menu[r+1:] for r in range(len(menu))]
        robust = tuple(min(totals[s][i] for s in remaining) for i in range(len(BUDGETS)))
        yield menu,publication,totals[menu],robust


def verify(folder):
    rows = json.loads((folder/'results.json').read_text())
    keyed = {(r['source'],r['algorithm'],r['cache'],r['price'],r['fail']):r for r in rows}
    expected = set(product(LABELS,ALGORITHMS,BUDGETS,PRICES,(False,True)))
    assert len(rows)==len(keyed) and set(keyed)==expected
    checked = strict = ties = 0
    for source,algorithm in product(LABELS,ALGORITHMS):
        full,costs = objects(folder,source,algorithm)
        answers = {m:(charge,nominal,robust)
                   for m,charge,nominal,robust in all_menus(full,costs)}
        assert len(answers)==21778
        for i,cache in enumerate(BUDGETS):
            for price in PRICES:
                nominal_key = (source,algorithm,cache,price,False)
                nominal = tuple(keyed[nominal_key]['bases'])
                value = answers[nominal][2][i]-price*answers[nominal][0]
                # Do strict improvements survive the best possible nominal tie break?
                nominal_score = keyed[nominal_key]['score']
                tied = [r[i]-price*c for c,t,r in answers.values() if t[i]-price*c==nominal_score]
                ties += len(tied)>1
                strict += max(tied)<keyed[(source,algorithm,cache,price,True)]['score']
                for fail in (False,True):
                    key = (source,algorithm,cache,price,fail)
                    record = keyed[key]
                    assert record['full']==full and record['baseline']==136*full
                    chosen = tuple(record['bases'])
                    def score(x):
                        return x[1+int(fail)][i]-price*x[0]
                    best = max(map(score,answers.values()))
                    assert chosen in answers
                    assert record['score']==best==score(answers[chosen]),(key,chosen,record,best)
                    assert record['nominal_after_failure']==value,(key,record,value)
                    checked += 1
        print(source,algorithm,len(answers),'menus verified')
    print(checked,'settings and nominal fallback scores passed')
    print('Nominal ties',ties,'strict improvements over best nominal tie break',strict)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    verify(Path(sys.argv[1]))
