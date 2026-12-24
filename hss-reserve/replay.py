# SPDX-License-Identifier: MIT
"""Replay release-asset counts as modeled jobs, not evidence of signature demand."""
import json,itertools
from reserve import solve,dedicated,check,constraints,prefixes

def leafs(n):return [(0,[]) for _ in range(n)]
def sample(mult=1):
    a=json.load(open('data/releases.json'))
    demand={r:sum(x['n'] for x in rs if x['stable'])*mult for r,rs in a.items()}
    m=lambda r,n:(demand[r],leafs(n))
    # Synthetic policy hierarchy, not the repos' actual signing architecture.
    embedded=(demand['openssl/openssl'],[
        m('zephyrproject-rtos/zephyr',4),m('FreeRTOS/FreeRTOS',4),m('espressif/esp-idf',4)])
    platform=(0,[m('tianocore/edk2',3),m('raspberrypi/firmware',3)])
    return (demand['curl/curl'],[embedded,platform]),demand

def rootheight(n):
    return next((h for h in (5,10,15,20,25) if 2**h>=n),None)

def main():
    print(sample()[1])
    print('height multiplier failures jobs optimal dedicated uniform idealNoScopes rootHeight peakHSM')
    for h,m,f in itertools.product((5,10),(1,4,16,64),(0,1,2)):
        s,ds=sample(m)
        a,jobs=solve(s,2**h,f)
        b=dedicated(s,2**h,f)
        assert check(s,a,2**h,f) and check(s,b,2**h,f)
        uni=[max(a)]*len(a)
        assert check(s,uni,2**h,f)
        pooled,_=solve((jobs,leafs(len(a))),2**h,f)
        assert sum(pooled)<=sum(a)<=min(sum(b),sum(uni))
        print(h,m,f,jobs,sum(a),sum(b),sum(uni),sum(pooled),rootheight(sum(a)),max(a))
    s,_=sample()
    for f in (0,1,2):
        a,_=solve(s,32,f);b=dedicated(s,32,f)
        print("allocation f",f,a,"versus dedicated",b)
if __name__=='__main__':main()
