"""Validate clients.cpp on arbitrary size orders and all dense menu scores.
Run python3 -B validation/dense_check.py . from the project root.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from csv import DictReader
from itertools import combinations,product
from pathlib import Path
from random import Random
import json
import subprocess
import sys
import tempfile

SOURCES = ('thawte','incommon','symantec')


def score(full,sizes,menu,price,fail,cache=0):
    # Explicit object absence and individual client downloads on the full
    # unmodified grid, sorted for the worst choice of lost clients.
    values = []
    for absent in (None,*menu) if fail else (None,):
        gains = []
        for i in range(len(sizes)):
            charge = min([full]+[sizes[j] for j in menu if j<=i and j!=absent])
            gains.append(full-charge)
        values.append(sum(sorted(gains)[:len(gains)-cache]))
    return min(values)-price*sum(sizes[j] for j in menu)


def synthetic():
    rng = Random(888341)
    for _ in range(1000):
        n,full,price = rng.randrange(10),rng.randint(2,80),rng.randint(0,4)
        sizes = tuple(rng.randint(1,full-1) for _ in range(n))
        k = rng.randrange(7)
        menus = [m for c in range(k+1) for m in combinations(range(n),c)]
        best = tuple(max(score(full,sizes,m,price,fail) for m in menus)
                     for fail in (False,True))
        yield (n,k,price,full,*sizes),best


def measured(root):
    rows = json.loads((root/'dense.json').read_text())
    keyed = {(r['source'],r['cache'],r['price'],r['fail']):r for r in rows}
    assert len(rows)==len(keyed)==36
    for src in SOURCES:
        with (root/'measurements'/(src+'.csv')).open(newline='') as data:
            table = {int(r['base']):int(r['der_bytes']) for r in DictReader(data)
                     if r['algorithm']=='ML-DSA-65' and r['number']=='256'}
        full = table[0]
        sizes=tuple(table[i] for i in range(120,256))
        for cache,price in product((0,34),(1,4,16)):
            pair=[]
            for fail in (False,True):
                r=keyed[src,cache,price,fail]
                menu=tuple(b-120 for b in r['bases'])
                assert r['algorithm']=='ML-DSA-65' and r['full']==full
                assert r['baseline']==136*full
                assert menu==tuple(sorted(set(menu))) and len(menu)<=6
                assert all(0<=i<136 for i in menu)
                assert score(full,sizes,menu,price,fail,cache)==r['score']
                if not fail:
                    fallback = score(full,sizes,menu,price,True,cache)
                assert fallback==r['nominal_after_failure']
                pair.append(r['score'])
            # The newest cache clients can be dropped for every menu.
            # Later objects are then unusable, have positive cost and
            # cannot improve either optimum. No other base is filtered.
            yield (136-cache,6,price,full,*sizes[:136-cache]),tuple(pair)


def main(root):
    tests = [*synthetic(),*measured(root)]
    lines = ''.join(' '.join(map(str,seq))+'\n' for seq,_ in tests)
    with tempfile.TemporaryDirectory(dir=root) as temp:
        exe = Path(temp).resolve()/'clients'
        src = Path(__file__).with_name('clients.cpp')
        subprocess.run(['c++','-std=c++17','-O2',str(src),'-o',str(exe)],check=True)
        out=subprocess.run([str(exe)],input=lines,text=True,check=True,capture_output=True)
    for (seq,expected),line in zip(tests,out.stdout.splitlines(),strict=True):
        assert tuple(map(int,line.split()))==expected,(seq,line,expected)
    print('Client scan matched 1000 synthetic instances and 36 dense optima')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main(Path(sys.argv[1]))
