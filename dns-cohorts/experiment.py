"""Deterministic event replays. Integer seconds. No sockets."""
# SPDX-License-Identifier: MIT
from csv import writer
from random import Random
import sys

T=3600
R=3540
V=7020
def run(C,delay,shift,seed):
    # A single seeded stream supplies successive modeled waits.
    # Global publication delay leaves absolute signature expiration fixed.
    rnd=Random(seed)
    end=121*R
    pub=[i*R+rnd.randint(0,shift) for i in range(122)]
    pub[0]=0
    events=[0]*end
    for t in range(T):
        while t<end:
            events[t]+=1
            i=t//R-int(t<pub[t//R])
            assert pub[i]<=t<pub[i+1]<=i*R+V
            lag=delay if delay<2 else rnd.randint(0,delay)
            t=min(t+C,i*R+V)+lag
    tail=events[90*R:120*R]
    count=best=sum(tail[:60])
    for k in range(60,len(tail)):
        count+=tail[k]-tail[k-60]
        best=max(best,count)
    if C==T and delay<=59:
        assert all(sum(events[e:e+delay+1])==T for e in range(V+88*R,V+119*R,R))
    return sum(tail),max(tail),best

def main():
    w=writer(sys.stdout,lineterminator='\n')
    w.writerow('cap delay publication_delay seed total peak1 peak60'.split())
    for C in (T,R,3420):
        for delay in (0,1,15,59,120,600):
            for shift in (0,60):
                for seed in (range(5) if delay>1 or shift else [0]):
                    w.writerow((C,delay,shift,seed,*run(C,delay,shift,seed)))

if __name__=='__main__':
    main()
