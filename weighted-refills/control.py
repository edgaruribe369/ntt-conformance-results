# SPDX-License-Identifier: MIT
"""Control menus from Zhou et al. (2026), Table 3, doi:10.1364/PRJ.590895.
The activation patterns and additional modes are modeled.
"""
from verify import F,I,sets,ss,combinations,replay

weights=(769,768,883,756,775)
def build(S):
    return tuple(F(w,ss(weights,S)) if i in S else 0 for i,w in enumerate(weights))

def check(s,support):
    modes=[build(S) for S in combinations(I,s)]
    z=list(build(support))
    z[0]+=F(1,1000)
    z[2]-=F(1,1000)
    assert sum(z)==1 and min(z)>=0
    v={S:min(ss(p,S) for p in modes) for S in sets}
    assert all(ss(z,S)>=v[S] for S in sets)
    assert z!=list(build(support)) and sum(x>0 for x in z)==s
    x=(F(1,5),)*5
    r=1-F(s,5)
    y=((1+r)/5,)*5
    h=(1+r)*r
    if s==4:
        # Partition lower bound at total 6/5
        assert v[(1,3)]==F(252,1061)
        h=(1+r-v[(1,3)])/4
        y=(h,h,h,v[(1,3)],h)
    assert sum(y)==1+r and min(y)>=F(1,5)
    assert max(ss(x,S)-v[S] for S in sets)==r
    assert max(ss(y,S)-v[S] for S in sets)==h
    assert all(v[S]==0 for S in combinations(I,5-s))
    cap=(y[0]+h-r,)+y[1:]
    assert sum(cap)==1+h
    for p in modes+[z]:
        for q in modes+[z]:
            replay(cap,x,y,p,q,1)
    print('active',s,'words',(len(modes)+1)**2,'capacity',1+h)

if __name__=='__main__':
    for s,S in [(2,(0,2)),(3,(0,2,4)),(4,(0,1,2,4))]:
        check(s,S)
