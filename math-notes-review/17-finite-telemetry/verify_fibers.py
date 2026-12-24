"""Independent elimination and bit-budget audit. Run python3 -B verify_fibers.py.

Checks all observed designs with only the standard library and the support
join and row interval procedure from check_transfer.py. Does not import
finite.py or use its branching solver or packed bit masks.
"""
from collections import Counter
from csv import DictReader
from functools import lru_cache
from itertools import accumulate, product
from math import prod
from pathlib import Path
from check_transfer import refine

ROOT = Path(__file__).resolve().parent
SOURCES = [ROOT.parent/'15-joint-telemetry'/'observations.csv']
SOURCES += [ROOT/f'run{i}.csv' for i in range(1,6)]
FIELDS = ('lookup_ns','unwrap_ns','read_ns','open_ns')
WIDTHS = (5000,7500,10000,12500,15000,20000,22500,25000,
          27500,30000,35000,40000,45000,50000)


def triples(table):
    """Compute weighted three-coordinate histograms."""
    hist = [Counter() for _ in range(4)]
    for x,v in table.items():
        for i,tab in enumerate(hist):
            tab[x[:i]+x[i+1:]] += v
    return hist


def solutions(table,low,high):
    """Solve integer echelon equations on deviations from one feasible table."""
    assert set(table)<=set(low) and all(low[x]<=table[x]<=high[x] for x in low)
    # Eliminate wider intervals first to leave small free-coordinate domains.
    cells = sorted((x for x in low if low[x]!=high[x]),key=lambda x:(low[x]-high[x],x))
    bounds = [range(low[x]-table[x],high[x]-table[x]+1) for x in cells]
    equations = {}
    for j,x in enumerate(cells):
        for i in range(4):
            equations.setdefault((i,x[:i]+x[i+1:]),{})[j]=1
    pivots = {}
    for row in equations.values():
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j]=row
                break
            base = pivots[j]
            left,right=base[j],row[j]
            row = {t:v for t in row.keys() | base.keys()
                   if (v:=left*row.get(t,0)-right*base.get(t,0))}
    free = sorted(set(range(len(cells)))-set(pivots))
    ranges = [bounds[j] for j in free]
    sums = list(map(sum,cells))
    bins = [0]*(sum(map(max,zip(*table)))+1)
    for x,c in table.items():
        bins[sum(x)] += c
    profiles = set()
    valid = 0
    for assignment in product(*ranges):
        delta = [0]*len(cells)
        for j,v in zip(free,assignment):
            delta[j] = v
        for j in sorted(pivots,reverse=True):
            row = pivots[j]
            # delta[j] is still zero, and all other entries are already known.
            v,remainder = divmod(-sum(delta[t]*c for t,c in row.items()),row[j])
            if remainder or v not in bounds[j]:
                break
            delta[j] = v
        else:
            # Verify the original equations independently of elimination.
            assert all(not any(tab.values()) for tab in triples(dict(zip(cells,delta))))
            counts = bins.copy()
            for s,v in zip(sums,delta):
                counts[s] += v
            assert min(counts)>=0 and sum(counts)==1920
            profiles.add(tuple(accumulate(counts[:-1])))
            valid += 1
    return len(free),prod(map(len,ranges)),valid,profiles


def check(profiles,design):
    """Check a proposed solution and rule out all strictly cheaper solutions.

    Every refinement separating a tied pair must raise one tick to at
    least one plus the number of trailing zero bits in that coordinate
    gap. Try that minimal refinement for each differing tick. Every
    separating extension dominates at least one such child.
    """
    cost = sum(design.values())
    lower = (len(profiles)-1).bit_length()
    assert cost>=lower and all(h>0 for h in design.values())
    assert len({tuple(p[t]%(2**h) for t,h in design.items())
                for p in profiles})==len(profiles)
    if cost==lower:
        return 0
    ticks = [i for i,col in enumerate(zip(*profiles)) if min(col)!=max(col)]
    values = sorted(tuple(p[t] for t in ticks) for p in profiles)

    @lru_cache(None)
    def feasible(widths):
        spare = cost-1-sum(widths)
        seen = {}
        for p in values:
            code = tuple(u%(2**b) for u,b in zip(p,widths))
            if code not in seen:
                seen[code]=p
                continue
            for i,(x,y) in enumerate(zip(p,seen[code])):
                d = abs(x-y)
                if d:
                    need=(d & -d).bit_length()
                    assert need>widths[i]
                    if need-widths[i]<=spare and feasible(widths[:i]+(need,)+widths[i+1:]):
                        return True
            return False
        return True
    assert not feasible((0,)*len(ticks))
    return feasible.cache_info().currsize


def main():
    if not __debug__:
        raise ValueError("Enable assertions")
    with (ROOT/'results.csv').open(newline='') as source:
        rows=list(DictReader(source))
    keys={(int(r['run']),int(r['ns'])) for r in rows}
    assert len(rows)==84 and keys==set(product(range(6),WIDTHS))
    cases=trials=valid=distinct=branches=exceptions=0
    print("run ns free combinations tables profiles bits lower-budget states")
    for i,path in enumerate(SOURCES):
        with path.open(newline='') as source:
            times=[tuple(int(r[f]) for f in FIELDS) for r in DictReader(source)
                   if int(r['pass'])>=4]
        assert len(times)==1920
        for row in rows:
            if int(row['run'])!=i:
                continue
            ns=int(row['ns'])
            table=Counter(tuple(t//ns for t in x) for x in times)
            low,high,_=refine(triples(table))
            assert len(low)==int(row['candidate_cells'])
            dims,choices,count,profiles=solutions(table,low,high)
            assert count==int(row['tables']) and len(profiles)==int(row['curves'])
            widths=[max(c)-min(c) for c in zip(*profiles)]
            assert max(widths,default=0)==int(row['max_spread'])
            assert sum(x!=0 for x in widths)==int(row['uncertain_ticks'])
            assert (len(profiles)-1).bit_length()==int(row['index_bits'])
            design=dict(tuple(map(int,p.split('/'))) for p in row['tick_width'].split())
            assert all(0<=t<len(widths) for t in design)
            assert sum(design.values())==int(row['residue_bits'])
            states=check(profiles,design)
            if count>1:
                cases+=1
                trials+=choices
                valid+=count
                distinct+=len(profiles)
                branches+=states
                exceptions+=states>0
                print(i,ns,dims,choices,count,len(profiles),sum(design.values()),states)
    assert cases==16 and exceptions==3
    print("All 84 reports. Non-singletons",cases,"free tuples",trials,
          "tables",valid,"profiles",distinct,"gap cases",exceptions,
          "lower-budget states",branches)


if __name__=='__main__':
    main()

