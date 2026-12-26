"""Check common DER overhead and menu-size transitions independently."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction
from pathlib import Path
from itertools import product
import sys
from menu_check import LABELS,ALGORITHMS,BASES,BUDGETS,PRICES,objects,all_menus


def check(root):
    offsets = {}
    for label in LABELS:
        full,sizes = objects(root,label,ALGORITHMS[0])
        for alg in ALGORITHMS:
            alt,table = objects(root,label,alg)
            diff = alt-full
            assert all(table[b]-sizes[b]==diff for b in BASES)
            assert diff==offsets.setdefault(alg,diff)
        menus = list(all_menus(full,sizes))
        for i,price,fail in product(range(2),PRICES,(False,True)):
            bucket = {}
            for m,cost,nominal,robust in menus:
                value = (robust if fail else nominal)[i]-price*cost
                if len(m) not in bucket or bucket[len(m)][0]<value:
                    bucket[len(m)] = value,m
            x = [max((value-price*n*diff,n) for n,(value,_) in bucket.items())
                 for diff in offsets.values()]
            if x[0][1]==x[-1][1]: continue
            print(label,BUDGETS[i],price,'robust' if fail else 'nominal',x)
            for n,(value,m) in sorted(bucket.items(),reverse=True):
                lower = max([Fraction(value2-value,price*(n2-n)) for n2,(value2,_) in bucket.items() if n2>n]+[0])
                upper = min([Fraction(value-value2,price*(n-n2)) for n2,(value2,_) in bucket.items() if n2<n]+[max(offsets.values())])
                if lower<=upper:
                    print('   ',m,lower,upper,value)
    print('Common shifts on measured grid',offsets)


if __name__=='__main__':
    check(Path(sys.argv[1]))
