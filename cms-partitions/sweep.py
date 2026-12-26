# SPDX-License-Identifier: MIT
from plan import cost,intervals,NEW,LIMIT
from fractions import Fraction
for a in (1,4,16):
    top=None
    changes=reversals=examined=0
    for n in range(1,40):
        last=0
        for lo,hi,b,c in intervals(n,a):
            assert lo==last+1
            last=hi
            examined+=1
            changes+=(hi-lo+1)*(b!=c)
            reversals+=(hi-lo+1)*(b>c)
            for p in (lo,hi):
                before=cost(n,b,NEW,p,a)
                after=cost(n,c,NEW,p,a)
                assert after<=before
                drop=Fraction(before-after,before)
                if top is None or drop>top[0]:
                    top=(drop,n,p,b,c,before,after)
        assert last==LIMIT
    print(a,*top,changes,reversals,examined)
