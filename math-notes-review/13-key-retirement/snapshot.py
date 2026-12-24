"""Single-snapshot comparison with Paper 14. All thresholds use exact fractions."""
from fractions import Fraction as Q
from math import comb
from io import StringIO
from pathlib import Path
import csv
import sys


def miss(N,k,m):
    """Probability of missing a fixed k-set when m distinct units are sampled."""
    if not (N>=1 and 0<=k<=N and 0<=m<=N):
        raise ValueError("invalid counts")
    if k+m>N:
        return Q(0)
    if m<k:
        k,m=m,k
    return Q(comb(N-m,k),comb(N,k))


def minimum(N,k,alpha=Q(1,20)):
    if not (0<k<=N and Q(0)<=alpha<1):
        raise ValueError("invalid target")
    # Double the upper bracket first so that low sampling depths stay cheap.
    lo,hi=0,1
    while miss(N,k,hi)>alpha:
        lo,hi=hi,min(2*hi,N)
    while hi-lo>1:
        mid=(lo+hi)//2
        if miss(N,k,mid)>alpha:
            lo=mid
        else:
            hi=mid
    return hi


def report():
    out=StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['N','failures','checks','risk','one_fewer_risk'])
    for k in (1,2,5,10,100,1000,30000):
        N=480000
        m=minimum(N,k)
        a,b=miss(N,k,m),miss(N,k,m-1)
        if not a<=Q(1,20)<b:
            raise AssertionError("incorrect bracket")
        w.writerow([N,k,m,format(float(a),'.12f'),format(float(b),'.12f')])
    return out.getvalue()


if __name__=='__main__':
    path=Path(__file__).with_name('audit-scale.csv')
    if '--check' in sys.argv:
        if path.read_bytes()!=report().encode():
            raise ValueError("audit-scale.csv mismatch")
        print("Checked seven exact 5% thresholds against their predecessors.")
    else:
        path.write_bytes(report().encode())
