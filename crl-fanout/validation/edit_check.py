"""Enumerate the one-edit and fixed-count comparisons without the planner.

Run python3 -B validation/edit_check.py . from the project root.
Each row gives robust optimum, one-edit optimum, fixed-count optimum,
and full-only cost. Both restricted comparisons permit the empty menu.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product
from pathlib import Path
import sys

from menu_check import ALGORITHMS, BUDGETS, LABELS, PRICES, all_menus, objects


def compare(folder):
    for source,algorithm in product(LABELS,ALGORITHMS):
        full,sizes = objects(folder,source,algorithm)
        table = [(frozenset(menu),charge,nominal,robust)
                 for menu,charge,nominal,robust in all_menus(full,sizes)]
        assert len(table)==21778
        for i,price in product(range(len(BUDGETS)),PRICES):
            ordinary = max(n[i]-price*c for _,c,n,_ in table)
            # Unique in this grid. Do not silently select a tied nominal menu.
            base, = [m for m,c,n,_ in table if n[i]-price*c==ordinary]
            best = edit = fixed = 0
            for m,c,_,r in table:
                value = r[i]-price*c
                best = max(best,value)
                # Zero or one deletion and zero or one addition, allowing
                # an exchange. All enumerated menus already meet the cap.
                if len(m-base)<=1 and len(base-m)<=1:
                    edit = max(edit,value)
                if len(m)==len(base):
                    fixed = max(fixed,value)
            yield best,edit,fixed,136*full


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    for row in compare(Path(sys.argv[1])):
        print(*row)
