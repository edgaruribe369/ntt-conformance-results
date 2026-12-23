"""Worst expected log loss with prescribed (possibly biased) mean angle errors."""
from itertools import product
from math import log, cos, radians, exp, isclose
from pathlib import Path
import csv, io, sys, unittest
from stacks import loss, power, optimize, endpoint_dp


def check(tol,mu):
    if not(len(tol)==len(mu) and all(abs(b)<=d for b,d in zip(mu,tol))):
        raise ValueError('invalid mean')
    return tuple((1+b/d)/2 if d else .5 for b,d in zip(mu,tol))


def dependent(gaps,tol,mu,eta,independent=False):
    loss(gaps,tol,eta)
    p=(.5,*check(tol,mu),.5)
    r=(0.,*tol,0.)
    value=-len(tol)*log(eta)
    for i,x in enumerate(gaps):
        a,b=p[i:i+2]
        both=a*b if independent else max(a+b-1.,0.)
        for s,t,mass in [(1,1,both),(1,-1,a-both),(-1,1,b-both),(-1,-1,1-a-b+both)]:
            value-=2*mass*log(cos(x+t*r[i+1]-s*r[i]))
    return value


def integration(gaps,tol,mu,eta):
    p=check(tol,mu)
    cuts=sorted({0.,1.,*(v if i%2==0 else 1-v for i,v in enumerate(p))})
    total=0.
    for a,b in zip(cuts,cuts[1:]):
        u=(a+b)/2
        errors=[d if (u if i%2==0 else 1-u)<v else -d for i,(d,v) in enumerate(zip(tol,p))]
        total-=(b-a)*log(power(gaps,errors,eta))
    return total


def records():
    for name,degree in [('seven',[5]*6),('eleven',[5]*10),('edge',[20,20,2,2,2])]:
        eta=.995 if name=='edge' else .98
        tol=tuple(map(radians,degree))
        gaps=optimize(radians(90),tol)
        base=loss(gaps,tol,eta)
        floor=endpoint_dp(gaps,tol,eta)[0]
        for f in (0,.1,.25,.5,.75,1):
            for shape in ('common','alternating','reverse','one'):
                signs={'common':[1]*len(tol),'alternating':[(-1)**i for i in range(len(tol))],
                       'reverse':[-(-1)**i for i in range(len(tol))],
                       'one':[1]+[0]*(len(tol)-1)}[shape]
                mu=[s*f*d for s,d in zip(signs,tol)]
                ell=dependent(gaps,tol,mu,eta)
                ref=integration(gaps,tol,mu,eta)
                other=dependent(gaps,tol,mu,eta,True)
                assert isclose(ell,ref,abs_tol=1e-12)
                assert ell>=other-1e-12 and exp(-ell)>=floor-1e-12
                yield [name,shape,f,*[format(x,'.11g') for x in
                      (exp(-base),exp(-ell),exp(-other),floor,100*(exp(-ell)-exp(-base)))]]


class Tests(unittest.TestCase):
    def test_couplings(self):
        for deg in [(5,5),(2,1,4),(0,2,5),(1,1,2,1,2)]:
            ds=tuple(map(radians,deg))
            g=optimize(radians(90),ds)
            self.assertAlmostEqual(dependent(g,ds,[0]*len(ds),.9),loss(g,ds,.9))
            for f in product((-.8,0,.3,1),repeat=len(ds)):
                mu=[a*b for a,b in zip(ds,f)]
                z=dependent(g,ds,mu,.9)
                self.assertAlmostEqual(z,integration(g,ds,mu,.9))
                self.assertGreaterEqual(z+1e-12,dependent(g,ds,mu,.9,True))
    def test_point_masses(self):
        d=tuple(map(radians,(20,20,2,2,2)))
        g=optimize(radians(90),d)
        for e in product(*[(-x,x) for x in d]):
            self.assertAlmostEqual(dependent(g,d,e,.995),-log(power(g,e,.995)))
    def test_inputs(self):
        with self.assertRaises(ValueError):
            check((1,),(-2,))


def report():
    s=io.StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow('case shape fraction centered_geo specified_geo independent_geo minimum_power change_pp'.split())
    w.writerows(records())
    return s.getvalue()


if __name__=='__main__':
    if not unittest.main(argv=sys.argv[:1],exit=False).result.wasSuccessful():
        sys.exit(1)
    path=Path(__file__).with_suffix('.csv')
    text=report()
    if '--check' in sys.argv:
        left=list(csv.reader(io.StringIO(text)))
        right=list(csv.reader(io.StringIO(path.read_text())))
        assert len(left)==len(right) and left[0]==right[0]
        for a,b in zip(left[1:],right[1:]):
            assert a[:3]==b[:3] and len(a)==len(b)
            assert all(isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-9)
                       for x,y in zip(a[3:],b[3:]))
    else:
        path.write_bytes(text.encode('ascii'))
