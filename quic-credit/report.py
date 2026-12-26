# SPDX-License-Identifier: MIT
from csv import DictReader
from fractions import Fraction as F
from itertools import product
from policy import solve
with open('games.csv') as f:
    games=list(DictReader(f))
for name,price in product(('all','local','templates','direct65'),('1200','2400','4800')):
    rows=[g for g in games if g['family']==name and g['price']==price]
    results=[]
    for k in ['pure','two','three']:
        gaps=[F(r[k])-F(r['unrestricted']) for r in rows]
        results.append((gaps.count(0),float(max(gaps)),rows[gaps.index(max(gaps))]['M']))
    print(name,price,'max actions',max(int(g['actions']) for g in rows),'matches/max gap/first cap',results)
with open('paths.csv') as f:
    paths=list(DictReader(f))
for local in (True,False):
    for alg,i in product(('ML-DSA-44','ML-DSA-65','ML-DSA-87'),('0','1')):
        rows=[r for r in paths if (r['label']=='local')==local and r['algorithm']==alg and r['intermediate']==i]
        possible=[int(r['M']) for r in rows if r['need']]
        print('local' if local else 'template',alg,i,len(rows),len(possible),min(possible,default='none'))
for m in (1200,1263,1350,1425,1426,1472):
    rows=[r for r in paths if int(r['M'])==m]
    b=int(rows[0]['base'])
    ds={int(r['need']) if r['need'] else None for r in rows}
    for r in (1,2,3,None):
        v,p=solve(b,ds,2400,r)
        print(m,b,r,round(float(v),5),{x:str(y) for x,y in p.items()})
with open('layout.csv') as f:
    layouts=list(DictReader(f))
for h,c in product(('48','50'),('0','1')):
    rows=[r for r in layouts if r['hs_overhead']==h and r['coalesce']==c]
    print('layout',h,c,len(rows),[(x['M'],x['algorithm'],x['need_span']) for x in rows if int(x['need_span'])>100])
