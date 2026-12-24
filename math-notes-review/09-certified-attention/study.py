"""Controlled scalar and denominator experiments, reproducible with Python 3.11+."""
from fractions import Fraction as F
from pathlib import Path
from math import log, exp
import argparse, csv, io
from scalar import interval, top, evaluate, events_bound

D = Path(__file__).resolve().parent


def rows():
    # Four equal blocks. Known values span negative, zero and positive.
    # The fifth, already read block has eight units of mass and value 1.
    for n in [4,8,16,32]:
        for h in [2,4,8,12]:
            for shape in ['constant', 'mixed', 'ordered']:
                vs = []
                for j in range(4):
                    if shape == 'constant':
                        v = [(-3,-1,1,3)[j]]*n
                    elif shape == 'mixed':
                        v = [(-3,-1,1,3)[i%4] for i in range(n)]
                    else:
                        v = [[-3,-2,0,1][j]+(i%3) for i in range(n)]
                    vs.append(tuple(v))
                for q in range(1,8):
                    fixed = ((1,)*8,0,0,0)
                    free = [(v,0,h,None) for v in vs]+[fixed]
                    known = [(v,0,h,n*h*q//8) for v in vs]+[fixed]
                    al,au,_ = interval(free)
                    bl,bu,k = interval(known)
                    assert al<=bl<=bu<=au and al<au
                    mid,ds,steps = top(known)
                    num,den=evaluate(known,ds)
                    assert mid == bu == num/den
                    yield [n,h,shape,q,*[float(z) for z in
                          (al,au,bl,bu,1-(bu-bl)/(au-al))],
                          int(bl>0 or bu<0),int(al>0 or au<0),k,events_bound(known),str(bu)]


def denominators():
    # Logit of an item is -distance*log(2). Compare global and finite envelopes.
    for n in [3,5,8,17,32]:
        for h in [1,2,4,8]:
            for s in sorted(set([1,n*h//4,n*h//2,3*n*h//4,n*h-1])):
                if not s:
                    continue
                q,r=divmod(s,h)
                a,b=divmod(s,n)
                hi=(n-q-int(r>0))+F(q,2**h)+(F(1,2**r) if r else 0)
                lo=F(n-b,2**a)+F(b,2**(a+1))
                chord=n+F(s,h)*(F(1,2**h)-1)
                jensen=n*exp(-log(2)*s/n)
                hoeff=jensen*exp((log(2)*h)**2/8)
                assert jensen<=float(lo)+1e-12 and lo<=hi<=chord<=n
                assert float(chord)<=hoeff+1e-11
                yield [n,h,s,n,jensen,hoeff,float(chord),float(lo),float(hi)]


def write(name,fields,records,check):
    buf=io.StringIO()
    writer=csv.writer(buf,lineterminator='\n')
    writer.writerow(fields.split())
    for row in records:
        writer.writerow([format(x,'.11g') if isinstance(x,float) else x for x in row])
    f=D/name
    if check:
        if name=='mass.csv':
            # Last digits of platform libm values may differ.
            expected=list(csv.reader(buf.getvalue().splitlines()))
            original=list(csv.reader(f.read_text().splitlines()))
            assert expected[0]==original[0]
            for a,b in zip(expected[1:],original[1:],strict=True):
                assert all(abs(float(x)-float(y))<=2e-10*max(1,abs(float(x)))
                           for x,y in zip(a,b,strict=True))
        else:
            assert f.read_text()==buf.getvalue(),name
    else:
        f.write_text(buf.getvalue())
    print(name,len(records))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--check',action='store_true')
    check=p.parse_args().check
    write('scalar.csv','n h shape eighths free_lo free_hi sum_lo sum_hi fraction_removed sum_sign free_sign iterations event_bound exact_max',list(rows()),check)
    write('mass.csv','n h total box_ub jensen_lb hoeffding_ub chord_ub exact_lb exact_ub',list(denominators()),check)
