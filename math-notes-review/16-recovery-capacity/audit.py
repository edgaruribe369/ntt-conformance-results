"""Independent exact tests. The labeled game never computes an interval demand."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from unittest import TestCase, main
from math import inf
from random import Random

from reserve import Reserve, EXAMPLE, paired_blocks


def game(c,jobs,f,rates,w):
    """Minimax over subsets of available individual jobs, grouping calendars by observation."""
    n=len(c)
    items=[(r,d) for r,d,q in jobs for _ in range(q)]
    future=tuple(z for z in product((0,1),repeat=n) if sum(z)<=f)
    @lru_cache(None)
    def solve(t,left,traces):
        if not left:
            return 0
        if t>n or any(items[i][1]<t for i in left):
            return inf
        groups={}
        for z in traces:
            groups.setdefault(z[:t+w],[]).append(z)
        worst=0
        eligible=[i for i in left if items[i][0]<=t]
        for prefix,paths in groups.items():
            free=c[t-1]*(1-prefix[t-1])
            optimum=inf
            for k in range(min(len(eligible),free+rates[t-1])+1):
                for action in combinations(eligible,k):
                    tail=tuple(i for i in left if i not in action)
                    val=max(0,k-free)+solve(t+1,tail,tuple(paths))
                    optimum=min(optimum,val)
            worst=max(worst,optimum)
        return worst
    val=solve(1,tuple(range(len(items))),future)
    return val if val<inf else None


def direct_potentials(model,p,w):
    """Solve unprojected inequalities iteratively, without conditional largest sums."""
    paths=list(model.scenarios())
    def key(z,t):
        return (t,tuple(r for r in z if r<=t+w)) if t else (0,())
    bound={(0,()):0}
    arcs=set()
    for z in paths:
        for b in range(1,model.n+1):
            v=key(z,b)
            u=key(z,b-1)
            bound[v]=0
            arcs.add((u,v,0))
            arcs.add((v,u,-p[b-1]))
            for a in range(1,b+1):
                demand=sum(q for r,d,q in model.jobs if r>=a and d<=b)
                supply=sum(model.c[t] for t in range(a,b+1) if t not in z)
                arcs.add((key(z,a-1),v,demand-supply))
    for _ in range(len(bound)):
        changed=False
        for u,v,cost in sorted(arcs):
            if bound[u]+cost>bound[v]:
                if v==(0,()):
                    return None
                bound[v]=bound[u]+cost
                changed=True
        if not changed:
            return {z:tuple(bound[key(z,t)] for t in range(1,model.n+1)) for z in paths}
    return None


def edf(model,outages,uses):
    slots=[]
    for t in range(1,model.n+1):
        for r,d,q in model.jobs:
            if r==t:
                slots.extend([d]*q)
        slots.sort()
        count=uses[t-1]+(0 if t in outages else model.c[t])
        if uses[t-1]:
            assert count<=len(slots)
        slots=slots[count:]
        assert not slots or min(slots)>t
    assert not slots


class Audit(TestCase):
    def test_labeled_games(self):
        total,feasible=0,0
        for n in [2,3]:
            windows=[(i,j,1) for i in range(1,n+1) for j in range(i,n+1)]
            for js,c,f,p,w in product(combinations_with_replacement(windows,3),
                                      product((0,1),repeat=n), (0,1,2),
                                      [(1,)*n,tuple(i%2 for i in range(n)),(2,)*n],range(n)):
                m=Reserve(c,js,f)
                answer=m.fast(p) if w==0 else m.worst(p,w)
                expected=game(c,js,f,p,w)
                self.assertEqual(expected,answer.price if answer else None,(c,js,f,p,w))
                feasible+=int(expected is not None)
                total+=1
        print('Labeled games, feasible',total,feasible)

    def test_prefixes(self):
        rng=Random(1616)
        feasible=prefixes=0
        for _ in range(650):
            n=rng.randint(2,7)
            js=[]
            for k in range(rng.randrange(2,10)):
                r=rng.randint(1,n)
                js.append((r,rng.randint(r,n),rng.randint(1,4)))
            m=Reserve([rng.randrange(5) for t in range(n)],js,rng.randint(0,2))
            p=[rng.randrange(7) for t in range(n)]
            for w in [0,1,n]:
                oracle=direct_potentials(m,p,w)
                self.assertEqual(m.feasible(p),oracle is not None)
                if oracle is None:
                    continue
                feasible+=1
                for z,profile in oracle.items():
                    res=m.policy(p,w,z)
                    self.assertEqual(profile,res.cumulative)
                    self.assertEqual(res.price,sum(k[-1] for k in res.chain))
                    edf(m,z,res.uses)
                    prefixes+=n
                if w==0:
                    self.assertEqual(m.fast(p).price,max(s[-1] for s in oracle.values()))
                if w==n:
                    self.assertEqual(m.worst(sum(q for a,b,q in js),n).price,
                                     max(s[-1] for s in oracle.values()))
        print('Direct systems, feasible, prefix comparisons',650*3,feasible,prefixes)

    def test_paired(self):
        checks=0
        for m,d in product((1,2,3),range(2,8)):
            R=paired_blocks(m,d,1)
            self.assertIsNone(R.fast(0))
            for p,w in product(range(1,d+1),range(d+1)):
                expected=d+(m-1)*max(0,d-p*(w+1))
                value=R.worst(p,w)
                self.assertEqual(expected,value.price)
                if not w:
                    self.assertEqual(expected,R.fast(p).price)
                checks+=1
        print('Two-date family',checks)

    def test_exact_rate(self):
        for f in range(1,5):
            R=Reserve([256]*8,EXAMPLE,f)
            floor=R.limit()[0]
            self.assertEqual(floor,112 if f==1 else 240)
            self.assertIsNone(R.fast(floor-1))
            vals=[R.fast(p).price for p in range(floor,321)]
            gains=[x-y for x,y in zip(vals,vals[1:])]
            self.assertEqual(gains,sorted(gains,reverse=True))
            self.assertGreaterEqual(min(gains),0)
            for budget in set(vals):
                self.assertEqual(R.exact_rate(budget),floor+vals.index(budget))
            self.assertIsNone(R.exact_rate(min(vals)-1))
        m=Reserve([256]*8,EXAMPLE,1)
        for p in range(112,225):
            self.assertEqual(m.fast(p).price,224+max(0,160-p)+max(0,128-p))
            self.assertEqual(m.worst(p,1).price,224)

    def test_limits(self):
        for c,js,f in [([],[],0),([3],[(0,1,1)],0),([1],[],-1),([1],[(1,1,-1)],0)]:
            with self.assertRaises(ValueError):
                Reserve(c,js,f)
        m=Reserve([0,0],[],1)
        self.assertEqual(m.exact_rate(0),0)
        self.assertRaises(ValueError,m.fast,[1,-1])
        self.assertRaises(ValueError,m.policy,1,0,(2,2))
        self.assertRaises(ValueError,m.worst,1,-1)
        self.assertEqual(Reserve([0,1],[(1,2,1)],0).fast(0).price,0)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('enable assertions')
    main()
