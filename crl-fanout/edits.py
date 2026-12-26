"""How much does the fully replanned menu gain over local repair?"""
# SPDX-License-Identifier: MIT
from itertools import combinations
from study import BASES,read,json
from planner import value


def comparison():
    with open('results.json') as f:
        results=json.load(f)
    menus=[set(path) for k in range(7) for path in combinations(range(len(BASES)),k)]
    for r,t in zip(results[::2],results[1::2]):
        sizes,full=read(r['source'],r['algorithm'])
        nominal={BASES.index(j) for j in r['bases']}
        local=fixed=0
        for m in menus:
            near=max(len(m-nominal),len(nominal-m))<=1
            same=len(m)==len(nominal)
            if near or same:
                v=value(sizes,[8]*17,full,sorted(m),r['cache'],r['price'])
                if near: local=max(local,v)
                if same: fixed=max(fixed,v)
        assert t['score']>=max(local,fixed)
        yield t['score'],local,fixed,136*full


if __name__=='__main__':
    for row in comparison():
        print(*row)
