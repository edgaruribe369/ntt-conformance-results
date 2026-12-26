# SPDX-License-Identifier: MIT
from csv import DictReader
from fractions import Fraction as F
from collections import defaultdict
import sys
from policy import solve
sys.path.insert(0,'validation')
from check_game import certificate
from check_sparse import circle,compare

if not __debug__:
    raise SystemExit('enable assertions')
compare(solve)
lookup=defaultdict(set)
with open('paths.csv') as f:
    for x in DictReader(f):
        m=int(x['M'])
        b=int(x['base'])
        key='local' if x['label']=='local' else 'templates'
        for name in ('all',key,'direct65' if x['algorithm']=='ML-DSA-65' and x['intermediate']=='0' else key):
            lookup[m,name].add((b,int(x['need']) if x['need'] else None))
with open('games.csv') as f:
    seen=set()
    for g in DictReader(f):
        m,name,L=int(g['M']),g['family'],int(g['price'])
        assert L in (1200,2400,4800) and (m,name,L) not in seen
        seen.add((m,name,L))
        rows=lookup[m,name]
        b,={v[0] for v in rows}
        ds=[v[1] for v in rows]
        opt,pure,mix,q=certificate(b,ds,L)
        assert int(g['actions'])==len(mix)
        assert F(g['unrestricted'])==opt and F(g['pure'])==pure
        for r,k in ((2,'two'),(3,'three')):
            v=F(g[k])
            assert opt<=v<=min(pure,opt+F(L,2*r))
            assert v==circle(b,ds,L,r)[0]
    assert len(seen)==3276
print(len(seen),'saddles and support costs verified')
for r in (-1,0,3.5,True):
    try:
        solve(1,[1],2,r)
    except ValueError:
        pass
    else:
        raise AssertionError(r)
