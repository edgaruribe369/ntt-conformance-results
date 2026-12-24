"""Exactly check finite deadline ranks, decoder designs and empirical reconstruction.

Use python3 -B audit.py with Python >=3.11. No third-party dependencies or
network access. Reference computations use indicator rows on the original cells,
integer elimination, subset spans, and moment equations. Calls to profiles.py
are comparisons against the evaluated implementation.
"""
from collections import Counter
from csv import DictReader
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, prod
from pathlib import Path
import profiles as model

ROOT = Path(__file__).resolve().parent


def residual(row, pivots):
    """Return a rationally equivalent quotient row up to nonzero scalar."""
    x = dict(row)
    for col in sorted(pivots):
        if col not in x:
            continue
        basis = pivots[col]
        a, b = basis[col], x[col]
        if a != 1:
            x = {k: a*v for k, v in x.items()}
        for j, y in basis.items():
            t = x.get(j, 0) - b*y
            if t:
                x[j] = t
            else:
                x.pop(j, None)
    if x:
        scale = gcd(*x.values())
        if x[min(x)] < 0:
            scale = -scale
        return {j: v//scale for j, v in x.items()}
    return x


def eliminate(rows):
    pivots = {}
    for row in rows:
        x = residual(row, pivots)
        if x:
            pivots[min(x)] = x
    return pivots


def structure(maxima):
    """Directly build every proper marginal row of codimension one."""
    cells = list(product(*(range(n+1) for n in maxima)))
    margin = {}
    for j, x in enumerate(cells):
        for i in range(len(maxima)):
            key = i, x[:i]+x[i+1:]
            margin.setdefault(key, {})[j] = 1
    pivots = eliminate(margin.values())
    assert len(cells)-len(pivots) == prod(maxima)
    return cells, pivots


def deadlines(durations, pivots, N):
    return [residual({i: 1 for i,v in enumerate(durations) if v<=t}, pivots)
            for t in range(N)]


def subsets(n):
    for k in range(n+1):
        yield from combinations(range(n), k)


def indicator(mask):
    return bool((mask & 3)==3 or (mask & 6)==6 or (mask & 12)==12)


def phase(delays, q):
    if q:
        return sorted(delays)[q-1]
    # Zero-coefficient gate with each input relevant, AB or BC or CD.
    return min(max(delays[i:i+2]) for i in range(3))


def direct_profile(totals, counts, N):
    return [sum(w for w,t in zip(counts,totals) if t<=q) for q in range(N)]


def grid_checks():
    grids = (
        ((2,),(3,)), ((1,),(2,),(3,)), ((1,),(2,),(1,),(2,)), ((2,3),),
        ((1,2),(2,)), ((2,2,2),(2,)), ((1,2),(1,2)), ((2,1),(2,),(2,)),
        ((1,1,1,1),(2,)), ((2,2),(2,2)))
    individual = queries = joint = decoded = corners = mixed = 0
    for blocks in grids:
        maxima = sum(blocks, ())
        M = sum(map(min,blocks))
        N = sum(maxima)
        width = M-len(blocks)+1
        cells,pivots = structure(maxima)
        groups = []
        start = 0
        for lengths in blocks:
            groups.append(tuple(range(start,start+len(lengths))))
            start += len(lengths)
        counts = [(17*i*i+31*i+5)%29 for i in range(len(cells))]
        hist = model.margins(dict(zip(cells,counts)),len(maxima))
        rows = []
        specs = []
        for qs in product(*(range(int(len(g)!=4),len(g)+1) for g in groups)):
            totals = [sum(phase([x[i] for i in g], k) for k,g in zip(qs,groups))
                      for x in cells]
            row = deadlines(totals,pivots,N)
            policy = [(g, model.quota(k) if k else indicator) for k,g in zip(qs,groups)]
            assert [model.duration(x,policy) for x in cells]==totals
            full = direct_profile(totals,counts,N)
            assert model.cdf(dict(zip(cells,counts)),policy,N)==full
            assert len(eliminate(row))==(width if all(qs) else 0)
            individual += 1
            for subset in subsets(N):
                actual = len(eliminate(row[t] for t in subset))
                assert actual==(min(width,sum(t<M for t in subset)) if all(qs) else 0)
                queries += 1
            # Simultaneously check the signed contrast of each CDF on every box.
            lookup = dict(zip(cells,totals))
            coeff = prod((-1)**(len(g)-k)*comb(len(g)-1,k-1) if k else 0
                         for g,k in zip(groups,qs))
            assert (M,len(blocks),coeff)==model.shape(maxima,policy)
            for offset in product(*(range(n) for n in maxima)):
                corners_t = [(lookup[tuple(a+b for a,b in zip(offset,step))],(-1)**sum(step))
                             for step in product((0,1),repeat=len(maxima))]
                aligned = all(len({offset[i] for i in g})==1 for g in groups)
                j = sum(offset[g[0]] for g in groups)
                for t in range(N):
                    ref = sum(s for delay,s in corners_t if delay<=t)
                    expected = (coeff*(-1)**(t-j)*comb(len(blocks)-1,t-j)
                                if aligned and j<=t<j+len(blocks) else 0)
                    assert ref==expected
                    corners += 1
            rows.append(row)
            specs.append((policy,full,coeff))
        assert len(eliminate(v for row in rows for v in row))==width
        joint += 1
        if len(rows)>1 and N<=6:
            # Mix the first and last policies, optionally recording a time for both.
            # The first policy on four simultaneous inputs has coefficient zero.
            requests = [(idx,t) for idx in (0,len(rows)-1) for t in range(N)]
            for sub in subsets(len(requests)):
                retained = [requests[i] for i in sub]
                actual = len(eliminate(rows[k][t] for k,t in retained))
                active = {t for k,t in retained if t<M and specs[k][2]}
                assert actual==min(len(active),width)
                mixed += 1
        for policy,full,coeff in specs:
            if not coeff:
                continue
            for read in combinations(range(M),width):
                obs = {i:full[i] for i in read}
                for target,expected,_ in specs:
                    assert model.reconstruct(maxima,hist,policy,obs,target)==expected
                    decoded += 1
    assert (individual,joint,queries,corners)==(25,10,2912,1354)
    print('Individual and shared ranks, deadline subsets, corner contrasts, decoded curves:',
          individual,joint,queries,corners,decoded)
    print("Mixed policy-deadline subsets:", mixed)


def partition_checks():
    """All nonempty subsets of all unordered two-block partitions on small grids."""
    count = 0
    for d,n in ((2,2),(3,2),(3,4),(4,2),(4,3),(4,4),(5,2)):
        cells,pivots = structure((n,)*d)
        blocks = []
        # Require membership of the first coordinate to remove exchange duplicates.
        for mask in range(1,2**d-1,2):
            u = [j for j in range(d) if mask>>j&1]
            v = [j for j in range(d) if not(mask>>j&1)]
            def total(x):
                # A first-arrival gate and a last-arrival gate. Components are labeled.
                return min(x[j] for j in u) + max(x[j] for j in v)
            blocks.append(deadlines([total(x) for x in cells],pivots,2*n))
        for sub in subsets(len(blocks)):
            if not sub:
                continue
            rank = len(eliminate(r for idx in sub for r in blocks[idx]))
            assert rank == 2+len(sub)*(2*n-3), (d,n,sub,rank)
            count += 1
        print('Two-stage grid, components, common ceiling, partitions, full extra rank:',
              d,n,len(blocks),2+len(blocks)*(2*n-3))
    # The assumption n>=2 is necessary. At n=1 there is a single unseen dimension.
    cells,pivots = structure((1,)*4)
    assert len(eliminate(deadlines([min(x[:2])+min(x[2:]) for x in cells],pivots,2)))==1
    print('Distinct nonempty families of two-stage partitions:',count)


def leading(truth,d):
    """Recover leading coefficient of the diagonal reliability polynomial by
    taking the d-th forward difference at equally spaced rational points."""
    y = [sum(j**x.bit_count()*(d-j)**(d-x.bit_count())
             for x,ok in enumerate(truth) if ok) for j in range(d+1)]
    for _ in range(d):
        y = [b-a for a,b in zip(y,y[1:])]
    assert not y[0]%factorial(d)
    return y[0]//factorial(d)


def gates():
    for d in range(1,10):
        for k in range(1,d+1):
            truth = [mask.bit_count()>=k for mask in range(1<<d)]
            assert leading(truth,d)==(-1)**(d-k)*comb(d-1,k-1)==model.gate_mu(d,model.quota(k))
    assert leading(list(map(indicator,range(16))),4)==0
    curves=[]
    for rowset,expected in [((1,2,4,1,2,4),-1), ((1,2,4,3,5,6),-6)]:
        span = model.spans(rowset,3)
        truth = []
        for mask in range(64):
            selected = [x for i,x in enumerate(rowset) if mask>>i&1]
            sums = {0}
            for a in selected:
                sums |= {a^v for v in sums}
            assert 1<<model.rank(selected)==len(sums)
            truth.append(len(sums)==8)
            assert span(mask)==truth[-1]
        assert expected==leading(truth,6)==model.gate_mu(6,span)
        print('Spanning gate, successful subset counts and leading coefficient:',
              [sum(ok for x,ok in enumerate(truth) if x.bit_count()==j) for j in range(7)],expected)
        policies = [(tuple(range(6)),span)]
        cells = list(product(range(3),repeat=6))
        totals = [next(t for t in range(3)
                       if truth[sum(1<<i for i,v in enumerate(cell) if v<=t)]) for cell in cells]
        weights = [(57*i*i+18*i+14)%97 for i in range(len(cells))]
        curves.append((policies,direct_profile(totals,weights,12)))
    hist = model.margins(dict(zip(cells,weights)),6)
    for source,ct in curves:
        for target,ref in curves:
            assert model.reconstruct((2,)*6,hist,source,{0:ct[0],1:ct[1]},target)==ref


def solve(integer_aug):
    """Fraction-free elimination with multiple right-hand sides. No pivoting is
    needed on the binomial moment matrices with ordered, distinct nodes."""
    A = [row.copy() for row in integer_aug]
    for j,row in enumerate(A):
        assert row[j]
        for i,p in enumerate(A):
            if i!=j and p[j]:
                z = [row[j]*u-p[j]*v for u,v in zip(p,row)]
                common = gcd(*z)
                A[i] = [t//common for t in z]
    return A


def gain(M,missing):
    """Compute the induced sup norm by eliminating moment equations."""
    k = len(missing)
    columns = list(missing)+[t for t in range(M) if t not in missing]
    W = solve([[comb(t,r) for t in columns] for r in range(k)])
    return max([F(1)]+[F(sum(abs(z) for z in row[k:]),abs(row[j])) for j,row in enumerate(W)])


def amplification():
    cases = 0
    with (ROOT/'rounding.csv').open() as f:
        for row in DictReader(f):
            b,M = int(row['phases']),int(row['bins'])
            grid = [(gain(M,miss),miss) for miss in combinations(range(M),b-1)]
            cases += len(grid)
            value,choice = min(grid)
            assert int(row['readings'])==M-b+1
            assert F(row['best_amplification'])==value
            assert tuple(map(int,row['omissions'].split()))==choice
            assert int(row['ties'])==sum(x==value for x,_ in grid)
            assert F(row['worst_amplification'])==max(x for x,_ in grid)
    print('Designs checked by eliminating binomial moment equations:',cases)


def serial_moments():
    """Compute moments from deletion histograms, with no signed representative."""
    with (ROOT/'observations.csv').open() as f:
        sample = [tuple(int(row[k+'_ns'])//25000 for k in ('lookup','unwrap','read','open'))
                  for row in DictReader(f) if int(row['pass'])>=4]
    maxima = tuple(map(max,zip(*sample)))
    M = sum(maxima)
    d = len(maxima)
    marg = [Counter(x[:i]+x[i+1:] for x in sample) for i in range(d)]
    with (ROOT/'recovery.csv').open() as f:
        profile = list(DictReader(f))
    assert len(profile)==M
    known = {int(r['bin']):int(r['counter']) for r in profile if r['counter']}
    unknown = [t for t in range(M) if t not in known]
    assert len(unknown)==d-1
    equations = []
    for j in range(1,d):
        # Vandermonde's identity. Each product omits at least one variable.
        moment = 0
        for power in product(range(j+1),repeat=d):
            if sum(power)!=j:
                continue
            drop = power.index(0)
            alpha = power[:drop]+power[drop+1:]
            moment += sum(weight*prod(comb(v,r) for v,r in zip(key,alpha))
                          for key,weight in marg[drop].items())
        # Sum of binom(t,j-1) over t=S,...,M-1 equals binom(M,j)-binom(S,j).
        rhs = len(sample)*comb(M,j)-moment-sum(comb(t,j-1)*v for t,v in known.items())
        equations.append([comb(t,j-1) for t in unknown]+[rhs])
    solved = solve(equations)
    for j,t in enumerate(unknown):
        known[t]=F(solved[j][-1],solved[j][j])
    for t,row in enumerate(profile):
        assert known[t]==int(row['prediction'])==sum(sum(x)<=t for x in sample)
    print('Direct moment decoder on held-out observations:',[(t,int(known[t])) for t in unknown])


def replay(n, c, fmax, bmax):
    """Neutral-time reserve via direct enumeration of every proposed split."""
    W = [[[0]*(n+1) for _ in range(bmax+1)] for _ in range(fmax+1)]
    for f in range(1,fmax+1):
        for b in range(bmax+1):
            for i in range(1,n+1):
                cost = i+W[f-1][b][i]
                if b:
                    after = W[f][b-1]
                    fail = W[f-1][b-1][i]
                    for k in range(1,i):
                        cost = min(cost,c+max(after[i-k],k+fail))
                W[f][b][i] = cost
    return [[row[n] for row in level] for level in W]


def admission():
    """Rebuild empirical comparisons by greedy pairing and polynomial products."""
    unit = 25000
    with (ROOT/'observations.csv').open() as f:
        sample = [r for r in DictReader(f) if int(r['pass'])>=4]
    laws = {'joined':Counter((int(r['total_ns'])+unit-1)//unit for r in sample)}
    for group in ('none','bytes','image'):
        buckets = {}
        for r in sample:
            a = int(r['lookup_ns'])+int(r['unwrap_ns'])
            b = int(r['read_ns'])+int(r['open_ns'])
            buckets.setdefault(r.get(group),[]).append((a,b))
        measure = Counter()
        for bucket in buckets.values():
            x = sorted(a for a,b in bucket)
            y = sorted((b for a,b in bucket),reverse=True)
            prev = len(bucket)
            for t in range((x[-1]+y[0]+unit-1)//unit+1):
                late = 0
                for v in x:
                    if v+y[late]>unit*t:
                        late+=1
                if late<prev:
                    measure[t]+=prev-late
                assert late<=prev
                prev=late
            assert prev==0
        assert sum(measure.values())==len(sample)
        laws[group] = measure
    W = replay(400,4,4,12)
    with (ROOT/'admission.csv').open() as f:
        rows = list(DictReader(f))
    assert len(rows)==48
    # Encode each count polynomial at an integer base larger than any
    # coefficient of the first four powers. Integer powers give all counts.
    base = len(sample)**4+1
    cases = set()
    for row in rows:
        h,b = int(row['h']),int(row['attempts'])
        name = row['report']
        cases.add((name,h,b))
        assert int(row['replay'])==W[h][b]
        mass = sum(cnt*base**t for t,cnt in laws[name].items())**h
        cum = []
        count = 0
        while mass:
            mass,y=divmod(mass,base)
            count+=y
            cum.append(count)
        assert count==len(sample)**h
        for p in (90,95,99):
            q=next(k for k,cnt in enumerate(cum) if 100*cnt>=p*count)
            assert q==int(row['q'+str(p)])
            if p>90:
                assert q+W[h][b]==int(row['reserve'+str(p)])
    assert cases==set(product(laws,range(1,5),(4,8,12)))
    print('Admission comparisons reconstructed using all split points:',len(cases))


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    gates()
    grid_checks()
    partition_checks()
    amplification()
    serial_moments()
    admission()
    print('All finite profile checks passed.')


if __name__=='__main__':
    main()
