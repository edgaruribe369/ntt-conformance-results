"""Independent checks for the rank theorem, report transfer and live counters."""
from fractions import Fraction
from itertools import accumulate, combinations, product
from math import comb
from layout import rank,choose,summarize,prices,hits,unpack,intervals
from study import SAMPLES, TRACE, ROOT, designs, workloads, prediction, ranks
import csv


def all_layouts(n,m,k):
    for positions in combinations(range(1,n),k-1):
        widths = tuple(b-a for a,b in zip((0,*positions),(*positions,n)))
        if max(widths) <= m:
            yield widths


def parts(widths):
    return list(zip(accumulate(widths,initial=0),accumulate(widths)))


def score(cost,layout):
    return sum(cost[t] for t in parts(layout))


def exact_rank(matrix):
    pivots={}
    for row in matrix:
        v={i:Fraction(x) for i,x in enumerate(row) if x}
        while v:
            j=min(v)
            if j not in pivots:
                pivots[j]={i:u/v[j] for i,u in v.items()}
                break
            g=v[j]
            for i,u in pivots[j].items():
                v[i]=v.get(i,0)-g*u
                if not v[i]:
                    del v[i]
    return len(pivots)


def binary_rank(n,m,k):
    """Construct real layout witnesses via prefixes, reduce their indicators mod two."""
    bits = {(a,b):1 << j for j,(a,b) in enumerate(intervals(n,m))}
    pivots = {}

    def add(x):
        while x:
            i=x.bit_length()
            if i not in pivots:
                pivots[i]=x
                return
            x ^= pivots[i]

    prev = {0:0}
    count = 0
    for layer in range(1,k+1):
        nxt={}
        for a,mask in prev.items():
            for b in range(a+1,min(n,a+m)+1):
                if k-layer <= n-b <= (k-layer)*m:
                    candidate = mask ^ bits[a,b]
                    if b in nxt:
                        # A common completion cancels. Each row is a layout difference.
                        add(candidate ^ nxt[b])
                        count += 1
                    else:
                        nxt[b] = candidate
        prev=nxt
    dif=len(pivots)
    add(prev[n])
    return dif,len(pivots),count


def check_small():
    cases = paths = 0
    for n in range(1,11):
        for m in range(1,n+1):
            cols = intervals(n,m)
            for k in range(1,n+1):
                if n>m*k:
                    continue
                layouts = list(all_layouts(n,m,k))
                design = [set(parts(w)) for w in layouts]
                rows = [[int(t in r) for t in cols] for r in design]
                r = rank(n,m,k)
                assert len(set().union(*design))==r['intervals']
                assert exact_rank(rows)==r['prices']
                assert binary_rank(n,m,k)[:2]==(r['choice'],r['prices'])
                # Independently form the price matrix using only one- and two-page jobs.
                jobs = [(i,) for i in range(n)] + list(combinations(range(n),2))
                loss = [[sum((4096*(b-a)+16) for a,b in blocks if any(a<=i<b for i in job))
                         for job in jobs] for blocks in design]
                assert exact_rank(loss)==r['prices']
                cases += 1
                paths += len(layouts)
    print('Rational rank cases and enumerated layouts',cases,paths)


def tie():
    # Integral of t^s under density alpha*t**(alpha-1), followed by binomial expansion.
    checks = 0
    for n in range(2,9):
        for p,h in ((1,1),(4096,16),(3,7)):
            alpha = Fraction(h,p)
            pr = {i:sum((-1)**j*comb(i,j)*alpha/(alpha+n-i+j) for j in range(i+1))
                  for i in range(n+1)}
            assert min(pr.values())>0 and sum(comb(n,i)*pr[i] for i in pr)==1
            for w in range(1,n+1):
                no_hit=sum(comb(n-w,i)*pr[i] for i in range(n-w+1))
                assert (1-no_hit)*(p*w+h)==p*w
                checks += 1
    print('Rational tie checks',checks)


def gap_example():
    jobs = [[(0,),(0,),(1,2)],[(0,),(2,),(0,1)]]
    assert sorted(sum(jobs[0],()))==sorted(sum(jobs[1],()))
    values=[[score(prices(4,3,4096,16,batch),w) for w in all_layouts(4,3,2)]
            for batch in jobs]
    assert values==[[20528,32832,36912],[32832,24624,36912]]
    # Two different nonnegative logs agree on every 4-chunk layout.
    a=[(i,) for i,v in enumerate((5,21,16,16,21,5)) for _ in range(v)]
    a += [(i,i+2) for i in range(4) for _ in range(5)]
    b=[(i,i+1) for i in range(5) for _ in range(16)]
    x,y=[prices(6,3,1,1,q) for q in (a,b)]
    for i,j in x:
        assert x[i,j]-y[i,j]==6*(4*(j-i)-6)
    for k in range(2,7):
        for w in all_layouts(6,3,k):
            assert score(x,w)-score(y,w)==36*(4-k)
    assert summarize(x,6,3,4,'prices')==summarize(y,6,3,4,'prices')
    assert summarize(x,6,3,4,'transfer')!=summarize(y,6,3,4,'transfer')
    print('Histogram and cross-budget examples confirmed')


def reports():
    trials = 0
    for n in range(2,10):
        jobs=[tuple(i for i in range(n) if mask>>i&1)
              for mask in range(1,1<<n) if mask%5!=2 and mask%7!=3]
        for m in range(2,n+1):
            hs = hits(n,m,jobs)
            for (a,b),value in hs.items():
                assert value==sum(any(a<=i<b for i in job) for job in jobs)
            cost = prices(n,m,4096,16,jobs)
            k=(n+m-1)//m
            for mode in ('choice','prices','transfer'):
                data = summarize(cost,n,m,k,mode)
                for j in range(k,n+1):
                    weights,base = unpack(data,j)
                    layouts = list(all_layouts(n,m,j))
                    shifts={score(cost,w)-score(weights,w) for w in layouts}
                    assert len(shifts)==1
                    result=choose(data,j)
                    best=min((score(cost,w),w) for w in layouts)
                    assert result['widths']==best[1]
                    if mode=='transfer' or mode=='prices' and k==j:
                        assert result['bytes']==best[0] and base in shifts
                    else:
                        assert result['bytes'] is None
                    trials += 1
    print('Cross-count optimizer comparisons',trials)


def actual():
    for k in range(8,129):
        expected=rank(128,16,k)
        diff,price,attempted=binary_rank(128,16,k)
        assert (price,diff)==(expected['prices'],expected['choice'])
        if k in (8,9,10,16,32,113,114,128):
            print('chunks, prices, differences, generated differences',k,price,diff,attempted)
    assert (ROOT/'layouts.csv').read_text()==prediction()
    assert (ROOT/'ranks.csv').read_text()==ranks()
    with (TRACE/'reads.csv').open(newline='') as f:
        raw=[tuple(map(int,r.values())) for r in csv.DictReader(f)]
    with (ROOT/'observations.csv').open(newline='') as f:
        live=list(csv.DictReader(f))
    expected={}
    for name,w in designs():
        ids=[j for j,z in enumerate(w) for _ in range(z)]
        for mode in ('call','last','query'):
            for batch,label in enumerate(SAMPLES):
                cache=set()
                prior=-1
                calls=returned=opened=amount=peak=0
                for q,i,size in raw:
                    if q//128!=batch:
                        continue
                    if prior!=q or mode=='call':
                        cache.clear()
                    prior=q
                    j=ids[i//4096]
                    calls+=1
                    returned+=size
                    if j not in cache:
                        if mode=='last':
                            cache.clear()
                        cache.add(j)
                        opened+=1
                        amount+=w[j]*4096+16
                    peak=max(peak,4096*sum(w[t] for t in cache))
                expected[name,mode,label]=(calls,returned,opened,amount,peak)
    for r in live:
        a,b,c,*values=r.values()
        assert tuple(map(int,values))==expected.pop((a,b,c))
    assert not expected and len(live)==126
    total=tuple(sum(int(r[k]) for r in live) for k in ('calls','returned','opens','bytes'))
    assert total==(87150,292518912,56942,1451575008)
    print('Recorded fixture counters',total)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check_small()
    tie()
    gap_example()
    reports()
    actual()
