"""Exact integer weights for the sensitivity experiment in the cyclic study."""
from math import prod
from pathlib import Path
from fractions import Fraction as F
import csv, io, sys, unittest
from records import cyclic_words, record
from collections import Counter

def bounds(k, m, a, b):
    n = k*m
    # p[h] counts free strings. d[h] fixes both ends to zero.
    p = [1, a+b]
    for j in range(2, max(n,k+1)):
        p.append(b*p[-1] + a*b*p[-2])
    d = [1, b] + [b*b*t for t in p]
    z = b*p[n-1] + a*d[n-1]
    runs = [((a**(s//2)*b**((s+1)//2) + b**(s//2)*a**((s+1)//2))*d[k-s])**m
            for s in range(1,k)]
    upper = k*sum(runs)+(2*(a*b)**(n//2) if n%2==0 else 0)
    def adjacent_zeros(j):
        v = sorted({(i+u)%k for i in (0,j) for u in (-1,1)})
        return prod(b*p[t-s-1] for s,t in zip(v,v[1:]+[v[0]+k]))**m
    pairs = k*sum(adjacent_zeros(j) for j in range(1,k))//2
    one = k*runs[0]
    return z, max(F(one-pairs,z), F(one**2,z*(one+2*pairs))), min(F(1),F(upper,z))

class Checks(unittest.TestCase):
    def test_bias(self):
        for k in range(2,8):
            for m in range(1,15//k+1):
                n = k*m
                xs = list(cyclic_words(n))
                freq = Counter(record(x,n,k) for x in xs)
                for a,b in [(1,4),(1,1),(2,1),(3,2)]:
                    w = [a**x.bit_count()*b**(n-x.bit_count()) for x in xs]
                    z,lo,hi = bounds(k,m,a,b)
                    self.assertEqual(sum(w),z)
                    actual = F(sum(u for x,u in zip(xs,w) if freq[record(x,n,k)]>1),z)
                    self.assertTrue(lo <= actual <= hi)

def report():
    f = io.StringIO()
    writer = csv.writer(f,lineterminator='\n')
    writer.writerow(['k','m','activity','lower','upper','target_1e-6'])
    for a,b in [(1,8),(1,4),(1,2),(3,4),(9,10),(99,100),(1,1),(101,100),(11,10),(3,2),(2,1),(4,1),(8,1)]:
        for m in (16,24,32,40):
            _,lo,hi = bounds(128,m,a,b)
            r = 'pass' if hi <= F(1,10**6) else 'fail' if lo>F(1,10**6) else 'unresolved'
            writer.writerow([128,m,str(F(a,b)),format(float(lo),'.12g'),format(float(hi),'.12g'),r])
    return f.getvalue()

if __name__ == '__main__':
    result = unittest.main(argv=sys.argv[:1],exit=False)
    if not result.result.wasSuccessful():
        sys.exit(1)
    path = Path(__file__).with_suffix('.csv')
    data = report().encode('ascii')
    if '--check' in sys.argv:
        assert path.read_bytes()==data
    else:
        path.write_bytes(data)
