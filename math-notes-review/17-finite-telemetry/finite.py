"""Exact arithmetic for benign synthetic timing histograms. No identities are inferred."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb, gcd, prod
from pathlib import Path
import csv
import io
import argparse

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / '15-joint-telemetry' / 'observations.csv'
WIDTHS = (5000,7500,10000,12500,15000,20000,22500,25000,27500,30000,
          35000,40000,45000,50000)
COMPONENTS = ('lookup_ns','unwrap_ns','read_ns','open_ns')


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==2304 and all(int(r["verified"])==1 for r in rows)
    assert {(int(r["pass"]),int(r["image"])) for r in rows}==set(product(range(24),range(96)))
    assert {(int(r["pass"]),int(r["order"])) for r in rows}==set(product(range(24),range(96)))
    data = [tuple(int(r[k]) for k in COMPONENTS) for r in rows]
    assert all(min(x)>=0 and sum(x)==int(r["total_ns"]) for x,r in zip(data,rows))
    return [x for x,r in zip(data,rows) if int(r['pass'])>=4]


def lines(x):
    return tuple((i,x[:i]+x[i+1:]) for i in range(len(x)))


def report(table):
    sums = Counter()
    for x,v in table.items():
        for key in lines(x):
            sums[key] += v
    return +sums


def candidates(sums):
    # Obtain every possible coordinate-0 value from a *different* deletion.
    domain = {v[0] for i,v in sums if i==1}
    return {(a,)+v for i,v in sums if i==0 for a in domain
            if all(sums.get(k,0)>0 for k in lines((a,)+v))}


def reduce_cells(cells,sums):
    """Force singleton lines or erase zero lines. None means a contradiction."""
    cells,sums = set(cells),dict(sums)
    byline = {k:set() for k in sums}
    for x in cells:
        for k in lines(x):
            byline[k].add(x)
    todo = list(byline)
    fixed = {}
    while todo:
        k = todo.pop()
        row = byline[k]
        v = sums[k]
        if v<0 or (v and not row):
            return None
        if not row or (v and len(row)>1):
            continue
        for x in sorted(row):
            if v:
                fixed[x]=v
            cells.remove(x)
            for j in lines(x):
                byline[j].remove(x)
                sums[j]-=v
                todo.append(j)
    return fixed,cells,{k:v for k,v in sums.items() if v}


def expand(cells,sums):
    """Split the nonnegative integer fiber on the most tightly bounded cell."""
    if not cells:
        if not sums:
            yield {}
        return
    upper,x = min((min(sums[k] for k in lines(x)),x) for x in cells)
    for v in range(upper+1):
        left = sums.copy()
        for k in lines(x):
            left[k]-=v
        reduced = reduce_cells(cells-{x},left)
        if reduced is None:
            continue
        chosen,rest,remainder = reduced
        if v:
            chosen[x]=v
        for y in expand(rest,remainder):
            yield {**chosen, **y}


def cumulative(table,M):
    bins = [0]*(M+1)
    for x,v in table.items():
        bins[sum(x)] += v
    for i in range(1,M+1):
        bins[i] += bins[i-1]
    return tuple(bins[:-1])


def profiles(sums,M):
    support = candidates(sums)
    fixed,rest,left = reduce_cells(support,sums)
    results = set()
    size=0
    for alt in expand(rest,left):
        table = {**fixed, **alt}
        assert report(table)==sums
        size+=1
        results.add(cumulative(table,M))
    return len(support),len(rest),sum(left.values())//4,size,sorted(results)


def widths(profiles):
    """Fewest low bits identifying the binned CDF for these fixed margins.

    Enumerate each allocation of a given cost. Start at the information bound.
    A modulus larger than a coordinate's range separates all its values.
    """
    if not profiles:
        raise ValueError("empty input fiber")
    if len(profiles)==1:
        return {}
    caps = {t:(max(row)-min(row)).bit_length() for t,row in enumerate(zip(*profiles))
            if max(row)>min(row)}
    ticks = sorted(caps)
    offsets = [sum(caps[v] for v in ticks[:i]) for i in range(len(ticks))]
    packed = [sum((x[t] % (1<<caps[t])) << shift for t,shift in zip(ticks,offsets))
              for x in profiles]

    def choose(i,cost,mask):
        if cost==0:
            if len({z & mask for z in packed})==len(packed):
                return {}
            return None
        if i==len(ticks) or cost>sum(caps[t] for t in ticks[i:]):
            return None
        t = ticks[i]
        for h in range(min(cost,caps[t]),-1,-1):
            new = mask | (((1<<h)-1)<<offsets[i])
            trial = choose(i+1,cost-h,new)
            if trial is not None:
                if h:
                    trial[t] = h
                return trial
        return None

    for budget in range((len(profiles)-1).bit_length(),sum(caps.values())+1):
        choice = choose(0,budget,0)
        if choice is not None:
            return dict(sorted(choice.items()))
    raise AssertionError("full-width design failed")


def test_row(name,data,w):
    table = Counter(tuple(v//w for v in row) for row in data)
    maxima = tuple(map(max,zip(*table)))
    M = sum(maxima)
    sums = report(table)
    n,core,unresolved,total,curves = profiles(sums,M)
    plan = widths(curves)
    def code(x):
        return tuple(x[t]%(1<<h) for t,h in plan.items())
    book = {code(c):c for c in curves}
    truth = cumulative(table,M)
    assert len(book)==len(curves) and book[code(truth)]==truth
    bounds = [max(c)-min(c) for c in zip(*curves)]
    bits = sum(plan.values())
    return [name,w,' '.join(map(str,maxima)),len(table),len(sums),n,core,unresolved,
            0 if min(maxima)==0 else M-3,total,len(curves),sum(b>0 for b in bounds),
            max(bounds,default=0),(len(curves)-1).bit_length(),bits,
            ' '.join(f'{t}/{h}' for t,h in plan.items())]


def encode(rows):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator='\n')
    writer.writerows(rows)
    return out.getvalue().encode()


def study():
    rows = [['run','ns','ceilings','observed','baseline_cells','candidate_cells','remaining_cells',
             'remaining_weight','universal_rank','tables','curves','uncertain_ticks','max_spread',
             'index_bits','residue_bits','tick_width']]
    for i,path in enumerate([SOURCE]+[ROOT/f'run{j}.csv' for j in range(1,6)]):
        data = read(path)
        for w in WIDTHS:
            row = test_row(i,data,w)
            rows.append(row)
            if w==25000 or row[10]>1:
                print(*row)
    return encode(rows)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('enable assertions')
    cli=argparse.ArgumentParser()
    cli.add_argument('--write',action='store_true')
    args=cli.parse_args()
    output=study()
    table=ROOT/'results.csv'
    if args.write:
        table.write_bytes(output)
    else:
        assert table.read_bytes()==output
    print("All 84 designs checked.")

