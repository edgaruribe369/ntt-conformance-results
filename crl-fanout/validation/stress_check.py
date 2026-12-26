"""Independent exact supporting intervals, using all 21,778 candidate menus."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction
from pathlib import Path
import sys
from menu_check import objects, all_menus


def envelope(root,source,algorithm,index):
    data = objects(root,source,algorithm)
    print(source,algorithm,'cache',index*34,'price',16)
    raw = []
    for menu,cost,a,b in all_menus(*data):
        g = a[index]-16*cost
        m = a[index]-b[index]
        raw.append((m,g,menu))
    previous = None
    efficient=[]
    for m,g,menu in sorted(raw,key=lambda x:(x[0],-x[1],x[2])):
        if previous is None or g>previous:
            efficient.append((m,g,menu))
            previous = g
    print('Nondominated coordinate pairs',len(efficient))
    for m,g,menu in efficient:
        lo = max([Fraction(0)]+[Fraction(y-g,x-m) for x,y,_ in raw if x>m])
        hi = min([Fraction(1)]+[Fraction(g-y,m-x) for x,y,_ in raw if x<m])
        if lo<=hi:
            ties=[k for x,y,k in raw if (x,y)==(m,g)]
            print(lo,hi,'G',g,'M',m,ties)


if __name__=='__main__':
    envelope(Path(sys.argv[1]),'symantec','ML-DSA-65',1)
    envelope(Path(sys.argv[1]),'incommon','ML-DSA-87',0)
