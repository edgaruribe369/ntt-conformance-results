"""Universal integer lower bounds for stationary independent pair excitation."""
from fractions import Fraction as F
from pathlib import Path
import csv, io, sys, unittest
from collector import Collector, coupons

def two_pairs(n,target):
    """Bound F on each interval by its largest two local and global masses."""
    pending = [(F(1,3),F(1,2),0)]
    visited = 0
    while pending:
        l,h,depth = pending.pop()
        visited += 1
        # q(1-q) increases and (1-q)^2 decreases on this interval.
        a = h*(1-h)
        ceiling = Collector(2,(1-l)**2,a,a)
        if ceiling.exact(n) < target:
            continue
        mid = (l+h)/2
        for q in (l,mid,h):
            if Collector.paired(2,q).exact(n) >= target:
                return q, visited
        if depth >= 32:
            raise ArithmeticError("unresolved branch")
        pending.extend(((l,mid,depth+1),(mid,h,depth+1)))
    return None,visited

def compare(m, target):
    design = Collector.paired(m, F(1,m))
    # Relax the aggregate requirement, moving its mass to idle. Use one of
    # the m equal local labels in the aggregate slot and m-1 further locals.
    relaxed = Collector(m-1, design.a, design.a, design.a)
    n = design.deadline(target)
    lo = relaxed.deadline(target)
    assert relaxed.bounds(lo-1)[1] < target <= relaxed.bounds(lo)[0]
    assert design.bounds(n-1)[1] < target <= design.bounds(n)[0]
    assert lo <= n
    optimal,q,boxes = lo,F(1,m),0
    if lo < n:
        if m != 2:
            raise ArithmeticError("unresolved optimum")
        for optimal in range(lo,n+1):
            q,b = two_pairs(optimal,target)
            boxes += b
            if q is not None:
                break
    assert q is not None and Collector.paired(m,q).passes(optimal,target)
    return (m, target, lo, n, n-lo, optimal, q, boxes,
            format(float(target-relaxed.bounds(lo-1)[1]),'.10g'))

def report():
    f = io.StringIO()
    p = csv.writer(f,lineterminator='\n')
    p.writerow(['m','target','universal_lower','nominal_upper','gap','optimal','attaining_q','boxes','margin_below_at_lower_minus_one'])
    for m in (2,3,4,5,6,7,8,12,16,24,32,48,64,96,128):
        for t in (F(1,2),F(9,10),F(19,20),F(99,100),F(999,1000)):
            p.writerow(compare(m,t))
    return f.getvalue()

def cover(probs,n):
    s = F(0)
    for mask in range(1<<len(probs)):
        s += (-1)**mask.bit_count() * (1-sum(p for i,p in enumerate(probs) if mask>>i&1))**n
    return s

class Checks(unittest.TestCase):
    def test_relaxation(self):
        for m in range(2,7):
            ideal = Collector.paired(m,F(1,m))
            r = Collector(m-1,ideal.a,ideal.a,ideal.a)
            for n in (m,m+1,2*m,5*m):
                self.assertEqual(r.exact(n), cover((ideal.a,)*m,n))
                self.assertLessEqual(ideal.exact(n),r.exact(n))
                qs = [F(1,3+i) for i in range(m)]
                self.assertLessEqual(cover(coupons(qs),n),r.exact(n))

    def test_fixed_product(self):
        from itertools import combinations
        # Compare distinct rational (u,v) with u=1-q1, v=1-q2 and equal product.
        groups = {}
        for i in range(1,13):
            for j in range(i,13):
                groups.setdefault(i*j,[]).append((F(i,13),F(j,13)))
        count = 0
        for group in groups.values():
            for (x,y),(a,b) in combinations(group,2):
                self.assertEqual(x*y,a*b)
                self.assertLess(x,a)
                for n in (4,6,11):
                    left = cover(coupons((1-x,1-y,F(1,4))),n)
                    right = cover(coupons((1-a,1-b,F(1,4))),n)
                    self.assertLess(left,right)
                    count+=1
        self.assertGreater(count,30)

    def test_repeated_quota(self):
        # Exact finite-state check of the two-local quota comparison.
        from collections import defaultdict
        def distribution(a,b):
            g = F(1,4)
            probs = (g,a,b)
            quotas = (1,2,2)
            states = {(0,0,0):F(1)}
            out = []
            for i in range(12):
                nxt = defaultdict(F)
                for state,mass in states.items():
                    nxt[state] += mass*(1-sum(probs))
                    for j,p in enumerate(probs):
                        u = list(state)
                        u[j] = min(u[j]+1, quotas[j])
                        nxt[tuple(u)] += mass*p
                states = nxt
                out.append(states[quotas])
            return out
        uneven = distribution(F(1,2),F(1,12))
        even = distribution(F(1,4),F(1,4))
        self.assertEqual(uneven[:4],even[:4])
        for a,b in zip(uneven[4:],even[4:]):
            self.assertLess(a,b)

    def test_grid_extreme(self):
        r = [F(i,8) for i in range(1,8)]
        qs = {x+y-2*x*y for x in r for y in r}
        self.assertEqual(min(qs),F(7,32))
        for m in (5,6,8):
            for n in (m+1,3*m,9*m):
                peak = Collector.paired(m,min(qs)).exact(n)
                for q in qs:
                    self.assertLessEqual(Collector.paired(m,q).exact(n),peak)

if __name__ == '__main__':
    result = unittest.main(argv=sys.argv[:1],exit=False)
    if not result.result.wasSuccessful():
        sys.exit(1)
    f = Path(__file__).with_suffix('.csv')
    data = report().encode('ascii')
    if '--check' in sys.argv:
        assert f.read_bytes() == data
    else:
        f.write_bytes(data)
