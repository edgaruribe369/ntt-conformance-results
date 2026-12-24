# SPDX-License-Identifier: MIT
import csv
from statistics import median
with open('runs.csv') as f:
    rows=list(csv.reader(f))[1:]
D={(m,int(r),int(t),int(k),int(p)):(int(s),int(g),int(b) if b else None)
   for m,r,t,k,p,s,g,b in rows}
assert len(D)==len(rows)==12880
print('payload KEM positive median% max% maxTieDiff(pp) exactPositive minCapture% medianCapture%')
for p in sorted({e[4] for e in D}):
    for k in (768,1024):
        z=[(v,D[m,r,1,k,p]) for (m,r,t,j,q),v in D.items() if (t,j,q)==(0,k,p)]
        assert len(z)==322
        g=[100*a/s for (s,a,b),_ in z]
        diff=[100*abs(a-c)/s for (s,a,b),(s2,c,_) in z if s2==s]
        assert len(diff)==322
        f=[100*a/b for (_,a,b),_ in z if b]
        print(p,k,sum(a>0 for a in g),*(round(x,3) for x in
              (median(g),max(g),max(diff))),len(f),round(min(f),3) if f else '-',
              round(median(f),3) if f else '-')
print('map roots 4096B KEM768: median%, min%, max%')
for m in sorted({e[0] for e in D}):
    g=[100*a/s for (n,r,t,j,q),(s,a,b) in D.items() if (n,t,j,q)==(m,0,768,4096)]
    print(m,len(g),*(round(i,3) for i in (median(g),min(g),max(g))))
print('smallest positive ratio',min((a/b,key,a,b) for key,(s,a,b) in D.items() if b))
z=[]
for (m,r,t,j,q),(s,a,b) in D.items():
    if (t,j,q)==(0,768,4096):
        import json
        n=len(json.load(open('data/'+m+'.json'))['nodes'])-1
        assert s%5421==0
        ideal=4197*(2*n)+1224*(s//5421)
        assert ideal<=s-a
        z.append(100*(s-ideal)/s)
print('4 KiB 768 median ideal reduction%',round(median(z),3))
