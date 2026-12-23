# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline checks of the local Boolean bound, exact optimization and data replay."""
from itertools import product,combinations
import json
import unittest
from replay import HERE, NAMES, dp, gap, greedy, run, states, stats
from retain import select, unique

def subsets(n):
    for k in range(n-1):
        for inner in combinations(range(1,n-1),k):
            yield [0,*inner,n-1]

class Tests(unittest.TestCase):
    def test_two_input_mass(self):
        # Test all truth tables on a representative coordinate pair at each dimension.
        for d in range(2,9):
            unit=[1<<i for i in range(d)]
            demands=list(combinations(unit,2))+[(a,(1<<d)-1) for a in unit]
            for truth in range(16):
                def f(x):
                    return (truth>>(x&3))&1
                hits=sum(f(x^a)!=f(x) and f(x^b)!=f(x) for a,b in demands for x in range(1<<d))
                factor={0:0,1:3,2:4,3:3,4:0}[truth.bit_count()]
                self.assertEqual(hits*4,factor*(1<<d))

    def test_pair_overlap(self):
        for d in range(1,9):
            masks=[1<<i for i in range(d)]
            masks.extend(a|b for a,b in combinations(masks,2))
            def probes(x):
                return sum(1<<i for i,q in enumerate(masks) if (x&q).bit_count()%2)
            patterns=[probes(i) for i in range(1,1<<d)]
            self.assertTrue(all(a&b for a in patterns for b in patterns))
            minimal={a&b for a in patterns for b in patterns}
            self.assertTrue(all(1<<i in minimal for i in range(len(masks))))

    def test_identity(self):
        for d in range(2,6):
            for counts in product(range(5),repeat=d):
                r=sum(i%2 for i in counts)
                lost=sum(a+b-(a+b)%2 for a,b in combinations(counts,2))
                self.assertEqual(lost,(d-1)*(sum(counts)-r)+r*(r-1))

    def test_all_small_trajectories(self):
        # All 4-bit starting states follow by translation. Four moves, two stores, two objects.
        alphabet=list(product(range(4),repeat=2))
        for seq in product(alphabet,repeat=4):
            x=[(0,0),*seq]
            truth=stats(x,range(len(x)))
            choices=[(len(p),stats(x,p)) for p in subsets(len(x))]
            for individual in (False,True):
                k=0 if individual else 1
                answer=min(n for n,v in choices if v[k]==truth[k])
                self.assertEqual(len(greedy(x,individual)[0]),answer)
            for n,v in choices:
                self.assertEqual(v[1]==truth[1],v[0]+v[2]==truth[0]+truth[2])

    def test_budget(self):
        for seq in product(range(4),repeat=4):
            x=[(0,0)]+[(i&1,(i>>1)&1) for i in seq]
            for strict in (True,False):
                for sign in (1,-1):
                    best={}
                    for p in subsets(len(x)):
                        b,v,h=stats(x,p)
                        if not strict or b==stats(x,range(len(x)))[0]:
                            best.setdefault(len(p),[]).append(h)
                    self.assertEqual({k:(max if sign==1 else min)(s) for k,s in best.items()},
                                     {k:v for k,(v,p) in dp(x,strict,sign).items()})

    def test_matching_real_indices(self):
        hist=json.loads((HERE/'history.json').read_text())
        results=json.loads((HERE/'results.json').read_text())
        for f,d in hist.items():
            _,x=states(d)
            inputs=({name:[str(i) for i in range(d['n']) if m>>i&1]
                     for name,m in zip(NAMES,row)} for row in x)
            self.assertEqual([i for i,_ in select(inputs)],results[f]['joint_indices'])
            self.assertEqual(run(d),results[f])

    def test_completed_episodes(self):
        from retain import episodes
        from datetime import datetime,timedelta
        hist=json.loads((HERE/'history.json').read_text())
        results=json.loads((HERE/'results.json').read_text())
        for f,d in hist.items():
            t,x=states(d)
            rows=[{'at':z.strftime('%Y-%m-%dT%H:%M:%SZ'),
                   'stores':{s:[str(i) for i in range(d['n']) if m>>i&1]
                             for s,m in zip(NAMES,row)}} for z,row in zip(t,x)]
            for days in (0,1,7,30,90):
                y=[i for i,_ in episodes(rows,days)]
                r=results[f]['episodes'][str(days)]
                self.assertEqual(y,[0]+r['interior']+[len(rows)-1])
                self.assertEqual(len(y)-2,len(r['disjoint']))
        # Independently compare to every subset for short histories.
        for path in product([0,1],repeat=7):
            ds=[0,1,4,6,9,10,12]
            rows=[{'at':(datetime(2020,1,1)+timedelta(days=z)).strftime('%Y-%m-%dT%H:%M:%SZ'),
                   'stores':{'a':[],'b':['id'] if b else []}} for z,b in zip(ds,path)]
            for days in (0,2,5):
                intervals=[set(range(i,j)) for i in range(1,6) for j in range(i+1,7)
                           if not path[i-1] and not path[j] and all(path[i:j]) and ds[j]-ds[i]>=days]
                sizes=[len(p) for p in subsets(7) if all(s.intersection(p) for s in intervals)]
                self.assertEqual(len(list(episodes(rows,days))),min(sizes))
        with self.assertRaises(ValueError):
            list(episodes(rows[::-1],2))

    def test_bad_input(self):
        for seq in [[],[{}],[{'a':['x','x']}],[{'a':[]},{'b':[]}],[{'a':[None]}]]:
            with self.assertRaises(ValueError):
                list(select(seq))
        with self.assertRaises(ValueError):
            unique([('x',[]),('x',[])])

if __name__=='__main__':
    unittest.main()
