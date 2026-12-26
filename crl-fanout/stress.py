"""Supported designs on a specific empirical byte table using cap descent."""
# SPDX-License-Identifier: MIT
from fractions import Fraction
from planner import _limited,_terms,_prefix
from study import read,BASES


def main(source,algorithm,cache):
    print(source,algorithm,"cache",cache,"price",16)
    d,f=read(source,algorithm)
    p=_prefix([8]*17,cache)
    s=[f-v for v in d]
    cap=f*p[-1]
    raw=[]
    while cap>=0:
        g,path=_limited(s,p,[16*v for v in d],6,cap)
        m=_terms(path,s,p)[1]
        raw.append((m,g,tuple(BASES[i] for i in path)))
        cap=m-1
    efficient=[]
    for m,g,path in reversed(raw):
        if not efficient or g>efficient[-1][1]:
            efficient.append((m,g,path))
    print('Nondominated coordinate pairs',len(efficient))
    for m,g,path in efficient:
        lo=max([Fraction(0)]+[Fraction(y-g,x-m) for x,y,_ in efficient if x>m])
        hi=min([Fraction(1)]+[Fraction(g-y,m-x) for x,y,_ in efficient if x<m])
        if lo<=hi:
            print(lo,hi,'G',g,'M',m,[path])


if __name__=="__main__":
    main("symantec","ML-DSA-65",34)
    main("incommon","ML-DSA-87",0)
