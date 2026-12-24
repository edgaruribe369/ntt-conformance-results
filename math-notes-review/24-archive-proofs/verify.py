"""Independent small enumerator, second fixed-t optimizer and recorded run auditor."""
import csv
import json
from functools import cache
from itertools import accumulate
from fractions import Fraction
from math import comb
from study import ROOT, N, layouts, helpers, batches, digest_index, manifest, report, regimes, expected
from planner import curve, spectrum, plan, perfect, prefix_cost


def split(n):
    a = 1
    while 2*a < n:
        a *= 2
    return a


@cache
def partitions(n):
    result = [(n,)]
    if n > 1:
        a = split(n)
        result.extend(l+r for l in partitions(a) for r in partitions(n-a))
    return result


@cache
def direct(n,mask):
    if n == 1 or mask == 0:
        return 0
    a = split(n)
    l, r = mask % (1 << a), mask >> a
    return int(not l or not r)+direct(a,l)+direct(n-a,r)


def count(sizes,mask):
    total = 0
    for w in sizes:
        total += direct(w,mask % (1 << w))
        mask >>= w
    return total


def tiny():
    trials = optima = 0
    for n in range(1,13):
        best = {}
        for sizes in partitions(n):
            maximum = [0]*(n+1)
            sums = [0]*(n+1)
            for x in range(1 << n):
                k = x.bit_count()
                cost = count(sizes,x)
                maximum[k] = max(maximum[k],cost)
                sums[k] += cost
                trials += 1
            assert maximum == curve(sizes)
            mask = 0
            for k,(_,i) in enumerate(spectrum(sizes),1):
                mask |= 1 << i
                assert count(sizes,mask) == maximum[k]
                assert expected(sizes,k) == Fraction(sums[k],comb(n,k))
            for limit in range(maximum[1],(n-1).bit_length()+1):
                for upto,values in [(False,maximum),(True,list(accumulate(maximum,max)))]:
                    for k in range(1,n+1):
                        key = (n,len(sizes),k,upto,limit)
                        best[key] = min(best.get(key,n),values[k])
        for args,value in best.items():
            assert value == plan(*args)[0]
        optima += len(best)
    print('small partition/subset pairs',trials,'constrained optima',optima)


@cache
def naive(n):
    """Worst helper counts by direct allocation of k queries across two children."""
    if n == 1:
        return (0,0)
    a = split(n)
    b = n-a
    x,y = naive(a),naive(b)
    out = [0]*(n+1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            out[i+j] = max(out[i+j],u+v+int(bool(i)!=bool(j)))
    return tuple(out)


@cache
def price(n,m,t,d):
    """Minimize a direct block charge. No split discounts or planner lists."""
    if m == 1:
        if n > 2**d:
            return 10**8
        return max(v-i*t for i,v in enumerate(naive(n)))
    a = split(n)
    return min(price(a,j,t,d)+price(n-a,m-j,t,d)
               for j in range(max(1,m-n+a),min(m,a+1)))


def big():
    for d in range(3,10):
        checks = {t:price(N,64,t,d) for t in range(-1,10)}
        for k in range(1,N+1):
            for u in (False,True):
                value = min(k*t+v for t,v in checks.items() if t >= 0 or not u)
                assert value == plan(N,64,k,u,d)[0]
        print('441 records, singleton limit',d,'optimal for 64',plan(N,64,64,False,d)[0])
    count_pairs = 0
    for h in range(7):
        for d in range(h+1):
            for m in range(1 << (h-d), (1 << h)+1):
                for k in range(1,(1 << h)+1):
                    for u in (False,True):
                        a,w,t = plan(1 << h,m,k,u,d)
                        values = curve(w)
                        assert a == perfect(h,m,k,u,d)[0] == (max(values[:k+1]) if u else values[k])
                        count_pairs += 1
    for p in range(1025):
        for d in range(13):
            assert prefix_cost(p,d) == sum((p+(1 << j)-1) >> j for j in range(d+1))
    print('perfect cross-checks',count_pairs)
    for h in range(2,41):
        for j in range(1,h):
            m = 1 << j
            assert perfect(h,m,m)[0] == m*(h-j) - (m//2-1)
    assert plan(441,64,64)[0] == 144
    for invalid in [(0,1,1), (8,9,1), (8,1,9), (441,64,64,False,2)]:
        try:
            plan(*invalid)
        except ValueError:
            continue
        raise AssertionError(invalid)


def records():
    assert digest_index(manifest())(0,N).hex() == json.loads((ROOT/'versions.json').read_text())['root']
    assert (ROOT/'layouts.csv').read_text() == report()
    assert (ROOT/'regimes.csv').read_text() == regimes()
    rows = []
    for name,widths in layouts().items():
        for kind,j,ids in batches(widths):
            size = 32*len(list(helpers(widths,ids)))
            rows.append([name,kind,str(j),str(len(ids)),str(size)])
    with (ROOT/'observations.csv').open(newline='') as f:
        data = csv.reader(f)
        assert next(data) == ['layout','workload','case','records','helper_bytes']
        assert rows == list(data)
    assert (len(rows),sum(int(x[3]) for x in rows),sum(int(x[4]) for x in rows)) == (3591,233198,4064544)
    print('recorded byte totals and tables verified')


def window_tests():
    from windows import export, options, points
    assert export() == (ROOT/'windows.csv').read_text()
    for row in points()+points(4):
        limit,bound,total,one,peak,s = row
        w = tuple(map(int,s.split()))
        assert one <= limit and peak <= bound
        assert sum(len(list(helpers(w,list(range(i,i+64))))) for i in range(378)) == total
    checked = 0
    for n in range(1,10):
        for k in range(1,n+1):
            for m in range(1,n+1):
                for limit in {1, (n-1).bit_length()}:
                    candidates = list(options(n,m,k,n,limit))
                    direct_scores = []
                    for w in partitions(n):
                        if len(w) != m or max(w) > 1 << limit:
                            continue
                        worst = max(count(w,x) for x in range(1 << n) if x.bit_count() <= k)
                        total = sum(count(w,((1 << k)-1) << i) for i in range(n-k+1))
                        direct_scores.append((worst,total))
                    for bound in range(n+1):
                        true = min((s for peak,s in direct_scores if peak <= bound),default=None)
                        actual = min((s for peak,s,w in candidates if peak <= bound),default=None)
                        assert true == actual
                        checked += 1
    print('window optima and infeasible cases',checked)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    tiny()
    big()
    records()
    window_tests()
