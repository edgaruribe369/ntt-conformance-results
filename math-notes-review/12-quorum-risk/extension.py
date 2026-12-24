"""Count-law witnesses for a seven-member majority in larger populations."""
import csv
from fractions import Fraction as Q
from io import StringIO
from math import comb, floor
from pathlib import Path
import sys

P=Q(1,100)
T=Q(54,100)


def tail(n,x):
    return Q(sum(comb(x,j)*comb(n-x,7-j) for j in range(4,8)),comb(n,7))


def independent(z):
    return 35*z**4-84*z**5+70*z**6-20*z**7


def coefficient(p,t):
    derivative=140*p**3*(1-p)**3
    second=420*p**2*(1-p)**2*(1-2*p)
    D=(independent(t)-independent(p)-(t-p)*derivative)/(t-p)**2
    return p*(1-p)*(D-second/2)


def witness(n,j,p=P):
    """Three-point count law using adjacent nodes near the mean."""
    m,v=n*p,n*p*(1-p)
    if j<=m or j>n:
        raise ValueError("upper node outside the allowable range")
    a=floor(m-v/(j-m))
    if not 0<=a<a+1<j:
        raise ValueError("nodes unsuitable at this size")
    nodes=(a,a+1,j)
    q={}
    for i in nodes:
        l,u=[x for x in nodes if x!=i]
        q[i]=(v+(m-l)*(m-u))/((i-l)*(i-u))
    if min(q.values())<0:
        raise ValueError("negative mass")
    return q


def value(n,q):
    return sum(y*tail(n,i) for i,y in q.items())


def small(n):
    """Exact pairwise upper envelope for p=1/100 and 7 <= n <= 100."""
    if not 7<=n<=100:
        raise ValueError("outside small-fleet study")
    c,j=max((tail(n,x)/comb(x,2),x) for x in range(2,n+1))
    v=comb(n,2)*P*P
    y=v/comb(j,2)
    z=n*P-j*y
    q={0:1-z-y,1:z,j:y}
    assert min(q.values())>=0 and value(n,q)==c*v
    return q


def report():
    s=StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow(['N','type','nodes_and_mass','loss','N_times_excess','limit_for_witness'])
    cases=[(n,True) for n in range(7,101)]
    cases.extend((10**k,False) for k in range(2,7))
    for n,use_small in cases:
        q=small(n) if use_small else witness(n,round(T*n))
        y=value(n,q)
        w.writerow([n,'exact_upper' if use_small else 'witness',
                    '|'.join(str(i)+':'+str(z) for i,z in q.items()),y,
                    n*(y-independent(P)),'' if use_small else coefficient(P,T)])
    return s.getvalue()


if __name__=='__main__':
    path=Path(__file__).with_name('extension.csv')
    if '--check' in sys.argv:
        if path.read_bytes()!=report().encode():
            raise ValueError("extension.csv mismatch")
        print("Verified 94 finite maxima and five large-fleet witnesses")
    else:
        path.write_bytes(report().encode())
