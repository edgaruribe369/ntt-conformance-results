# SPDX-License-Identifier: MIT
from csv import DictReader
from collections import defaultdict
rows=defaultdict(dict)
with open('replay.csv') as f:
    for r in DictReader(f):
        p,a,u,d,e,k=(int(r[x]) for x in 'p a up down other copies'.split())
        rows[r['source'],p,a][r['policy']]=(a*u+d,u,d,e,k)
for label in ('enron','eu'):
    sub={key:r for key,r in rows.items() if key[0]==label}
    for name in ['one','individual','inherited','endpoints','affine']:
        pct=[(100*(1-r['retuned'][0]/r[name][0]),p,a) for (_,p,a),r in sub.items()]
        print(label,name,'strict',sum(x[0]>0 for x in pct),'max',max(pct))
    for p in [256,1024,4096,16384,65536,1048576]:
        r=sub[label,p,1]
        print(label,p,*(round(100*(1-r['retuned'][0]/r[name][0]),4) for name in ['one','inherited','endpoints']))
