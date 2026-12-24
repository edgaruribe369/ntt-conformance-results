# SPDX-License-Identifier: MIT
"""Exact finite-size cap-three matching guarantee checks."""
from fractions import Fraction
from itertools import product
from random import Random
from pathlib import Path
import csv,sys
from planner import plan,oracle

def bound(F):
    f,g,h=F[1:4]
    a=2*f-g;b=3*f-h;d=g-f;v=h-f
    if a<=0 or not 0<f<=g<=h:return None
    alpha=Fraction(b,a)
    if alpha>=1 and (2*alpha-1)*d<=2*v:
        return alpha
    return None

def main():
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../tree-views')
    D={(int(p),int(u),int(v)):int(f) for p,u,v,h,a,f in list(csv.reader(open(root/'sizes.csv')))[1:]}
    for p in sorted({p for p,u,v in D}):
        for kem in [768,1024]:
            F=[0]+[D[(p,k,0) if kem==768 else (p,0,k)] for k in (1,2,3)]
            a=bound(F);assert a is not None
            print(p,kem,a)
    r=Random(315)
    accepted=0
    for _ in range(30000):
        f,g,h=sorted(r.sample(range(1,100),3))
        F=[0,f,g,h];a=bound(F)
        if a is None:continue
        accepted+=1
        t,u,x,y,z=[r.randrange(0,10) for _ in range(5)]
        p12=(2*f-g)*(t+u)-(g-f)*(x+y)
        p13=(2*f-g)*t-(g-f)*(u+x+z)
        p23=(2*f-g)*t-(g-f)*(u+y+z)
        p123=(3*f-h)*t+(2*f-h)*u-(h-f)*(x+y+z)
        assert p123<=(a-1)*p12+Fraction(p13+p23,2)<=a*max(p12,p13,p23)
    print(f"{accepted} admissible random prices and weighted triples")
    F=[0,64805,66512,68216]
    child={0:[1],1:[2,3,4],2:[],3:[],4:[]};w={1:1200,2:1,3:1,4:1};e={2,3,4}
    M=plan(child,w,e,0,F,2)[0];T=plan(child,w,e,0,F,3)[0]
    assert T-2*M==195 and T<=bound(F)*M
    print(f"Positive-tail exact framing counterexample: matching={M}, triple={T}, excess over twice matching={T-2*M}")
    # sharpness on the allowed zero-tail topology
    w={1:1,2:0,3:0,4:0}
    M=plan(child,w,e,0,F,2)[0];T=plan(child,w,e,0,F,3)[0]
    assert Fraction(T,M)==bound(F)
    print(f"Zero-tail exact equality: ratio={Fraction(T,M)}")
if __name__=="__main__":main()
