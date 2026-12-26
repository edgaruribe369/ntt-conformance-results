# SPDX-License-Identifier: MIT
"""Independent b=1 removable-block checks and active archives on fixed data."""
import json
import sys

def check(H,v,W,b):
    # A block of length n can be removed when some run of n-b reports
    # fits a width-W blackout. This is monotone under deleting a prefix.
    start = ans = 0
    for end in range(len(v)+1):
        while end-start>b and all(v[end-1-d][2]-v[start+b-d][2]>=W for d in range(b+1)):
            start+=1
        left = v[start-1][1] if start else 0
        right = v[end][0] if end<len(v) else H
        ans = max(ans,right-left)
    return ans


def replay(H,v,W,D,required=frozenset()):
    # Enumerate candidate archives. A blackout plus one deletion can
    # discard at most m+1 records. No earlier records can affect service.
    n = len(v)
    m = 0
    i = 0
    for j,(_,_,t) in enumerate(v):
        while v[i][2]<=t-W:
            i+=1
        m = max(m,j-i+1)
    def robust(seq,extra):
        if len(seq)<=extra+1:
            return 0
        take = []
        for j in range(extra+1):
            cut = v[seq[-1-j]][2]-W
            p = len(seq)-1
            while p>=0 and v[seq[p]][2]>cut:
                p-=1
            p-=extra-j
            take.append(v[seq[p]][1] if p>=0 else 0)
        return min(take)
    def score(seq,future):
        # (worst endpoint before any next selection, worst with no
        # isolated loss, latest two retiring endpoints per future cutoff).
        a = [robust(seq,1),robust(seq,0)]
        p = 0
        for cutoff in future:
            while p<len(seq) and v[seq[p]][2]<=cutoff:
                p+=1
            a.extend((v[seq[p-1]][1] if p else 0,v[seq[p-2]][1] if p>1 else 0))
        return tuple(a)
    states = {():(0,(0,0))}
    j = 0
    for i,(l,r,t) in enumerate(v):
        j = max(i+1,j)
        while j<n and v[j][2]<t+W:
            j+=1
        cuts = [v[h][2]-W for h in range(i+1,j)] + [t]
        contenders = {}
        for seq,(size,values) in states.items():
            if values[0]+D<l:
                continue
            for new,c in [(seq,size),((seq+(i,))[-m-2:],size+1)]:
                if c==size and i in required:
                    continue
                profile = score(new,cuts)
                if profile not in contenders or c<contenders[profile][0]:
                    contenders[profile] = (c,new)
        states = {}
        for p,(c,s) in sorted(contenders.items(), key=lambda w:(w[1][0],tuple(-x for x in w[0]))):
            if any(all(x>=y for x,y in zip(u,p)) for _,u in states.values()):
                continue
            states[s] = (c,p)
    return min((c for c,v in states.values() if v[0]+D>=H),default=None)

def main(folder,plan,additional=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    from check_spans import read_trace, supports
    expected = {(name,level) for name in ("COW","T12") for level in (120000,600000,960000)}
    with open(plan) as stream:
        rows = json.load(stream)
    if additional:
        with open(additional) as stream:
            added = json.load(stream)
        assert len(added)==len(rows)
    for index,row in enumerate(rows):
        name,level = row['route'],row['level']
        expected.remove((name,level))
        t,x = read_trace(folder,name)
        H,utc = supports(t,x,level,True)
        stamps = [s for s,h in zip(t,x) if h>=level]
        v = [(l,r,s) for (l,r,_),s in zip(utc,stamps,strict=True)]
        D = check(H,v,300,1)
        assert D == row['any_phase']
        for key,field in [('unknown','any_phase'),('isolated','isolated_plan_worst'),
                          ('utc_at_common','utc_plan_worst')]:
            indices = row[key]
            assert indices == sorted(set(indices))
            assert all(0<=i<len(v) for i in indices)
            assert check(H,[v[i] for i in indices],300,1) == row[field]
        cost = replay(H,v,300,D)
        assert cost == len(row['unknown'])
        print(name,level,D,cost,flush=True)
        if additional:
            prior = frozenset(row['utc_at_common'])
            extra = added[index]
            assert extra==sorted(set(extra)) and prior.isdisjoint(extra)
            assert all(0<=i<len(v) for i in extra)
            repaired = [v[i] for i in sorted(prior.union(extra))]
            assert check(H,repaired,300,1)==D
            target = replay(H,v,300,D,prior)
            assert target==len(repaired)
            print("Optimal added",len(extra),"total",target,flush=True)
    assert not expected


if __name__=="__main__":
    main(*sys.argv[1:])
