# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product, combinations, permutations, chain
from pathlib import Path
import json
import unittest
import reserve as mod

def simulator(x, capacity):
    free = capacity
    for k in x:
        free = min(capacity, free-k)
        if free < 0:
            return False
    return True

def permuted(parts,use):
    choices = [[part] if i in use else set(permutations(part)) for i,part in enumerate(parts,1)]
    return (list(chain.from_iterable(seq)) for seq in product(*choices))

class Checks(unittest.TestCase):
    def test_inventory(self):
        for n in range(8):
            for x in product((-2,0,3), repeat=n):
                b = mod.summary(x)[3]
                self.assertTrue(simulator(x,b))
                if b:
                    self.assertFalse(simulator(x,b-1))

    def test_order_and_selection(self):
        costs = (3,1,2)
        for seq in product((-2,0,3), repeat=6):
            parts = [seq[i:i+2] for i in (0,2,4)]
            pairs = []
            for k in range(4):
                for use in combinations((1,2,3),k):
                    worst = max(max(sum(x[i:j]) for i in range(7) for j in range(i,7))
                                for x in permuted(parts,use))
                    self.assertEqual(worst,mod.reserve(parts,use))
                    pairs.append((worst,sum(costs[i-1] for i in use)))
            for h in range(19):
                ans = mod.choose(parts,h,costs)
                target = min((cost for n,cost in pairs if n<=h),default=None)
                self.assertEqual(None if ans is None else ans[0],target)
                if ans is not None:
                    self.assertLessEqual(mod.reserve(parts,ans[1]),h)
                    self.assertEqual(sum(costs[i-1] for i in ans[1]),target)

    def test_bound(self):
        for seq in product((-2,0,3), repeat=6):
            parts = [seq[i:i+2] for i in (0,2,4)]
            for flags in product((False,True),repeat=3):
                exact = [j+1 for j,f in enumerate(flags) if f]
                limits = [min(sum(max(0,v) for v in x),sum(max(0,-v) for v in x))
                          for x,f in zip(parts,flags) if not f]
                excess = mod.reserve(parts,exact)-mod.summary(seq)[3]
                self.assertTrue(0<=excess<=sum(sorted(limits)[-2:]))
        witness = [(2,-2),(5,),(-3,3)]
        self.assertEqual(mod.reserve(witness)-mod.reserve(witness,[1,2,3]),5)

    def test_replay_table(self):
        rows = json.loads((Path(__file__).parent/'results.json').read_text())['scenarios']
        self.assertEqual(len(rows),54)
        self.assertEqual([(r['ordered'],r['unordered'],r['count']) for r in rows
                          if r['percent']==95 and r['width']==15],
                         [(4253,5358,1),(1204,2151,4),(391,1142,4)])
        for r in rows:
            self.assertLessEqual(r['ordered'],r['unordered'])
            self.assertLessEqual(r['count_at_110pct'],r['count'])
            self.assertEqual(len(set(r['exact_blocks'])),r['count'])

    def test_different_input_rejected(self):
        with self.assertRaises(ValueError):
            mod.read(b'nothing')

if __name__=='__main__':
    unittest.main()
