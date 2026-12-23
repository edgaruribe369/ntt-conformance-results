"""Exact probability errors, compressed by block counts rather than by input."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import csv
import io
import sys
from audit import B


def counts(m, width):
    if width == 1:
        yield (m,)
    else:
        for a in range(m+1):
            for tail in counts(m-a, width-1):
                yield (a, *tail)


def evaluate(d, m, a, p):
    u=[1-Q(1,2**(d-1))*(1+a)**r*(1-a)**(d-r) for r in range(d+1)]
    f=[1]*d+[-1]
    v=[(1-p)*x+p*y for x,y in zip(u,f)]
    shared_norm=(1-p)*B(d,a)**m+p*B(d,Q(1))**m
    delta=max(Q(0),shared_norm-1)/B(d,Q(1))**m
    assert B(d,a)<=1
    assert ((1-p)*B(d,a)+p*B(d,Q(1)))**m<=1
    total=0
    err=Q(0)
    worst=Q(-1)
    ntypes=0
    for c in counts(m,d+1):
        w=factorial(m)//prod(factorial(r) for r in c)
        w*=prod(comb(d,r)**n for r,n in enumerate(c))
        sign=(-1)**c[-1]
        g=(1-p)*prod(x**n for x,n in zip(u,c))+p*sign
        h=prod(x**n for x,n in zip(v,c))
        optimal=g-delta*sign
        assert -1<=optimal<=1 and abs(g-optimal)==delta
        gap=abs(g-h)/2
        if gap>worst:
            worst, argmax=gap,c
        err+=gap*w
        total+=w
        ntypes+=1
    assert total==2**(d*m) and ntypes==comb(m+d,d)
    assert worst>=delta/2
    return (d,m,ntypes,total,float(worst),float(err/total),float(delta/2),
            " ".join(map(str,argmax)))


def report():
    f=io.StringIO()
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow("d m types inputs max_independent_error mean_independent_error minimax_error maximizing_counts".split())
    for m in (2,4,8,12,16,24,32):
        writer.writerow(evaluate(3,m,Q(1,5),Q(1,10**6)))
    return f.getvalue()


if __name__ == "__main__":
    path=Path(__file__).with_suffix(".csv")
    data=report()
    if "--check" in sys.argv:
        assert path.read_text()==data
    else:
        path.write_text(data)
    print(data)
