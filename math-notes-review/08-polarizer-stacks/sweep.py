"""Cos(4 theta) fits. Reproduce from aggregate cross-products or check the transcription.

Source: Bonilla Romero, Montoya Trejo and Sandoval Garcia (UNAM, 2019),
Practica 5, Table 5. See SWEEP.md. No third-party packages.
"""
import argparse
from pathlib import Path
import math as M
import csv, io, unittest, sys

D=Path(__file__).resolve().parent
labels='weighting xx00 xx01 xx02 xx11 xx12 xx22 xy0 xy1 xy2 yy'.split()


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(path):
    with path.open(encoding='ascii') as f:
        data=[list(map(float,r)) for r in csv.reader(f)]
    assert [r[0] for r in data]==list(range(0,201,10))
    ans=[]
    for method in ('ordinary','inverse_variance'):
        z=[[0.0]*4 for _ in range(4)]
        for t,y,sig in data:
            assert sig>0
            u=M.radians(4*t)
            v=(1,M.cos(u),M.sin(u),y)
            w=1 if method=='ordinary' else sig**(-2)
            for i in range(4):
                for j in range(4):
                    z[i][j]+=w*v[i]*v[j]
        ans.append([method]+[z[i][j] for i,j in ((0,0),(0,1),(0,2),(1,1),(1,2),
                                                (2,2),(0,3),(1,3),(2,3),(3,3))])
    return ans


def unpack(row):
    _,a,b,c,d,e,f,g,h,i,j=row
    return ((a,b,c),(b,d,e),(c,e,f)),(g,h,i),j


def solve(a,b):
    z=[list(row)+[val] for row,val in zip(a,b)]
    for i in range(3):
        j=max(range(i,3),key=lambda t:abs(z[t][i]))
        z[i],z[j]=z[j],z[i]
        z[i]=[v/z[i][i] for v in z[i]]
        for k in range(3):
            if k!=i:
                z[k]=[v-z[k][i]*u for v,u in zip(z[k],z[i])]
    return [row[-1] for row in z]


def residual(row,x):
    a,b,s=unpack(row)
    return s-2*dot(b,x)+sum(t*dot(u,x) for t,u in zip(x,a))


def physical(row):
    # Optimize offset on a grid of 0.001 degrees, positive gain and zero floor.
    a,b,s=unpack(row)
    best=(float('inf'),None)
    for i in range(-45000,45000):
        t=M.radians(i/250)
        v=(1,-M.cos(t),-M.sin(t))
        vv=sum(t*dot(u,v) for t,u in zip(v,a))
        p=max(0,dot(b,v))/vv
        ss=s-p*p*vv
        if ss<best[0]:
            best=(ss,[t*p for t in v])
    return best[1]


def results(rows):
    for name,coeff in [('ordinary',solve(*unpack(rows[0])[:2])),
                       ('inverse_variance',solve(*unpack(rows[1])[:2])),
                       ('zero_floor',physical(rows[0]))]:
        a,b,c=coeff
        peak=45+M.degrees(M.atan2(-c,-b))/4
        r=M.hypot(b,c)
        yield [name,a,b,c,peak,a+r,a-r,M.sqrt(residual(rows[0],coeff)/21)]


def csvtext(header,rows):
    s=io.StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow(header)
    for r in rows:
        w.writerow([r[0]]+[format(x,'.14g') for x in r[1:]])
    return s.getvalue()


def load(p):
    with p.open(encoding='ascii') as f:
        reader=csv.reader(f)
        next(reader)
        return [[r[0],*map(float,r[1:])] for r in reader]


def compare(a,b):
    assert len(a)==len(b)
    for x,y in zip(a,b):
        assert x[0]==y[0] and len(x)==len(y)
        assert all(M.isclose(u,v,abs_tol=1e-10,rel_tol=1e-10) for u,v in zip(x[1:],y[1:]))


class Tests(unittest.TestCase):
    def test_crossproducts(self):
        a,b,s=unpack(load(D/'sweep-stats.csv')[0])
        self.assertAlmostEqual(a[0][0],21)
        self.assertAlmostEqual(a[1][1]+a[2][2],21)
        x=solve(a,b)
        for row,t in zip(a,b):
            self.assertAlmostEqual(dot(row,x),t)
    def test_fits(self):
        fits=load(D/'sweep-fits.csv')
        for x in fits:
            self.assertTrue(47<x[4]<48)
        self.assertLess(fits[0][6],0)
        self.assertAlmostEqual(fits[2][6],0)
        self.assertLess(fits[0][7],fits[2][7])


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,help='Optional headerless CSV in degrees, uW, uW')
    ap.add_argument('--check',action='store_true')
    args=ap.parse_args()
    inputs=D/'sweep-stats.csv'
    fits=D/'sweep-fits.csv'
    if args.source:
        if args.check:
            compare(cross(args.source),load(inputs))
        else:
            inputs.write_text(csvtext(labels,cross(args.source)),encoding='ascii')
    out=list(results(load(inputs)))
    if args.check:
        compare(out,load(fits))
    else:
        fits.write_text(csvtext('fit a b c peak_degrees peak_uW floor_uW rmse_uW'.split(),out),
                        encoding='ascii')
    unittest.main(argv=sys.argv[:1])
