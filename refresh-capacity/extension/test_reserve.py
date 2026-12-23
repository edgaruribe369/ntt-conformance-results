# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Small independent offer/accept/decline game tree. Arithmetic in byte-time units."""
from itertools import product
from random import Random
import json
from reserve import feasible, fixed, nominal, suffix, threshold, policy


def oracle(t,a,d,s,b,v,c,fixed_flags=None):
    # Each returned cost counts certificate exchanges on the all-accepted branch only.
    # None means no robust plan from this state.
    work = [x*8000+c*v for x in s]
    def search(i,stamp,end,remaining):
        if i == len(t):
            return 0
        now = max(t[i]*v,end)
        def go(dt,new_stamp,debit):
            if now+dt <= (t[i]+d)*v:
                return search(i+1,new_stamp,now+dt,remaining-debit)
        values = []
        if fixed_flags is None or fixed_flags[i]:
            direct = go(work[0],t[i],0)
            if direct is not None:
                values.append(1+direct)
        if (fixed_flags is None or not fixed_flags[i]) and stamp is not None and t[i]-stamp <= a:
            reuse = go(work[1],stamp,0)
            if reuse is not None and (not remaining or go(work[2],t[i],1) is not None):
                values.append(reuse)
        return min(values) if values else None
    return search(0,None,0,b)


def check(t,a,d,s,b,v,c):
    expected = oracle(t,a,d,s,b,v,c)
    assert feasible(t,a,d,s,b,v,c) == (expected is not None), (t,a,d,s,b,v,c,expected)
    witness = policy(t,a,d,s,b,v,c)
    assert (witness is None) == (expected is None)
    def walk(i,stamp,end,remaining):
        if i == len(t):
            return
        now = max(t[i]*v,end)
        def go(dt,new_stamp,debit):
            finish = now + 8000*dt + c*v
            assert finish <= (t[i]+d)*v
            walk(i+1,new_stamp,finish,remaining-debit)
        if not i or now <= witness[i][remaining]:
            go(s[0],t[i],0)
        else:
            assert stamp is not None and t[i]-stamp <= a
            go(s[1],stamp,0)
            if remaining:
                go(s[2],t[i],1)
    if witness is not None:
        walk(0,None,0,b)
    flags = []
    last = None
    for x in t:
        full = last is None or x-last > a
        flags.append(int(full))
        if full:
            last = x
    k = sum(flags)
    assert suffix(t,a)[0]+1 == k
    assert fixed(t,d,s,b,v,flags,c) == (oracle(t,a,d,s,b,v,c,flags) is not None)
    for slack in (0,1,2):
        assert nominal(t,a,d,s,b,v,slack,c) == (expected is not None and expected<=k+slack)
    return int(expected is not None)


def run():
    count = good = 0
    for n in range(1,6):
        for gaps in product((1,3),repeat=n-1):
            t = [0]+[sum(gaps[:k]) for k in range(1,n)]
            for a,d,s,b,c in product(range(5),(2,5,8),[(3,1,4),(3,1,3)],range(3),range(2)):
                good += check(t,a,d,s,b,8000,c)
                count += 1
    rng = Random(24240)
    randomgood = 0
    for case in range(2000):
        n = rng.randint(1,8)
        t = sorted(rng.sample(range(50),n))
        a,d,c = rng.randint(0,50),rng.randint(1,28),rng.randint(0,5)
        s = (rng.randint(4,9),rng.randint(1,3),rng.randint(9,12))
        b,v = rng.randint(0,4),rng.randint(500,16000)
        randomgood += check(t,a,d,s,b,v,c)
        if case % 4 == 0:
            r = threshold(t,a,d,s,b,c)
            if r is None:
                assert oracle(t,a,d,s,b,10**12,c) is None
            else:
                assert oracle(t,a,d,s,b,r,c) is not None and oracle(t,a,d,s,b,r-1,c) is None
    return dict(grid=count,grid_feasible=good,seeded=2000,seeded_feasible=randomgood,
                seeded_threshold_checks=500,seed=24240)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
