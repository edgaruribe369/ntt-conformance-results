"""End-to-end replay, malformed input rejection, and ambiguity witnesses."""
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import json
import unittest
from collect import aggregate,pack,unpack,ROOT
from reports import M,D,C,encode,recover,det,primitive,increments,rows,matvec
from cover_check import LAYOUTS,LIMITS
from lab.verify import FLOOR_MISSES

LAB=ROOT/'lab'/'observations.csv'
X=list(map(list,FLOOR_MISSES))
Y=encode(X,64)


def missing(indices):
    return dict(Y,readings=[None if j in indices else z
                            for j,z in enumerate(Y['readings'])])


def collision(u,ordered):
    if not ordered:
        a,b=rows(tuple(max(v,0) for v in u)),rows(tuple(max(-v,0) for v in u))
    else:
        from itertools import accumulate
        a=[list(accumulate(max(v,0) for v in r[:-1])) for r in increments(u,0)]
        b=[list(accumulate(max(-v,0) for v in r[:-1])) for r in increments(u,0)]
    return a,b


class ReportTests(unittest.TestCase):
    def test_maximal(self):
        dets=[]
        for h in combinations(range(28),3):
            size,rem=divmod(abs(det(*(C[i] for i in h))),D*D)
            self.assertEqual(rem,0)
            dets.append(size)
        self.assertEqual((len(dets),min(dets),max(dets),len(set(dets)),dets.count(1)),
                         (3276,1,1288,535,20))
        self.assertEqual(sum(map(sum,M)),150)
        self.assertEqual(sum((64*sum(row)).bit_length() for row in M),252)

    def test_all_small(self):
        count=0
        for n in range(4):
            for h in combinations(range(28),n):
                self.assertEqual(recover(missing(h)),dict(status='unique',matrix=X))
                count+=1
        self.assertEqual(count,3683)

    def test_all_four(self):
        for ordered,targets in ((False,(19538,65)),(True,(20120,47))):
            sizes=Counter()
            for h in combinations(range(28),4):
                result=recover(missing(h),ordered=ordered)
                if result['status']=='unique':
                    self.assertEqual(result['matrix'],X)
                    sizes[1]+=1
                else:
                    self.assertEqual(result['status'],'ambiguous')
                    k=result['possibilities']
                    sizes[k]+=1
                    for name in ('first','last'):
                        witness=result[name]
                        self.assertNotEqual(result['first'],result['last'])
                        if ordered:
                            self.assertTrue(all(r==sorted(r) for r in witness))
                        self.assertEqual([i for i,(v,z) in enumerate(zip(
                            encode(witness,64)['readings'],Y['readings'])) if v!=z and i not in h],[])
                    self.assertTrue(any(all(a+j*b==v for row,step,truth in
                        zip(result['first'],result['step'],X)
                        for a,b,v in zip(row,step,truth)) for j in range(k)))
            self.assertEqual((sizes[1],max(sizes)),targets)
            self.assertEqual(sum(sizes.values()),20475)

    def test_repair(self):
        n=0
        for loss in [None,*range(28)]:
            for bad in range(28):
                if loss==bad:
                    continue
                report=missing((loss,))
                report['readings'][bad]+=1 if bad%2 else -1
                self.assertEqual(recover(report)['status'],'inconsistent')
                self.assertEqual(recover(report,True),
                                 dict(status='unique',matrix=X,repaired_index=bad))
                n+=1
        self.assertEqual(n,784)

    def test_layout_capacity(self):
        for j,layout in enumerate(LAYOUTS):
            limit=LIMITS[j]
            for group in layout:
                a,b=collision(primitive(group),j)
                cap=max(max(row) for row in a+b)
                self.assertGreater(cap,limit)
                first,second=encode(a,cap),encode(b,cap)
                self.assertEqual([i for i,(v,w) in enumerate(zip(first['readings'],
                    second['readings'])) if v!=w],list(group))
                for idx in group:
                    first['readings'][idx]=None
                self.assertEqual(recover(first,ordered=j)['status'],'ambiguous')

    def test_collector(self):
        for ordered in (False,True):
            with TemporaryDirectory() as tmp:
                folder=Path(tmp)/'run'
                args=(folder,'lab-v1',64,ordered)
                self.assertEqual(pack(LAB,*args),Y['readings'])
                for lost in range(7):
                    self.assertEqual(unpack(*args,omit=lost)['matrix'],X)
                with self.assertRaises(ValueError):
                    unpack(folder,'incorrect',64,ordered)
                (folder/'batch-0.json').unlink()
                self.assertEqual(unpack(*args)['matrix'],X)
                self.assertEqual(unpack(*args,omit=1)['status'],'insufficient')
                (folder/'batch-1.json').write_text('{}')
                with self.assertRaises(ValueError):
                    unpack(*args)

    def test_issues(self):
        for change in (dict(schema='bad'),dict(bound=0),dict(readings=[0]*27),
                       dict(readings=[True]*28),dict(extra=1)):
            with self.assertRaises(ValueError):
                recover(dict(Y,**change))
        with self.assertRaises(ValueError):
            recover(missing((0,1)),True)
        with self.assertRaises(ValueError):
            encode([[1]*5]*5,0)
        self.assertEqual(recover(missing(range(5)))['status'],'insufficient')
        self.assertEqual(recover(encode([r[::-1] for r in X],64),ordered=True)['status'],
                         'inconsistent')
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'bad.csv'
            head='writer,reader,case,miss\n'
            valid=[f'{i},{j},0,{int(j>=i)}\n' for i in range(5) for j in range(5)]
            p.write_text(head+''.join(valid))
            self.assertEqual(aggregate(p,1,True),
                             encode([[int(j>=i) for j in range(5)] for i in range(5)],1)['readings'])
            for lines in (valid[:-1],valid+[valid[0]],['5,2,0,1\n'],['0,0,0,2\n'],
                          ['0,0,0,1\n','0,1,0,0\n']+valid[2:]):
                p.write_text(head+''.join(lines))
                with self.assertRaises(ValueError):
                    aggregate(p,1,True)

    def test_examples(self):
        root=ROOT/'examples'
        for name,h in (('three',(0,8,26)),('four',(2,11,12,22))):
            self.assertEqual(json.loads((root/(name+'.json')).read_text()),missing(h))
        self.assertEqual(json.loads((root/'matrix.json').read_text()),X)


if __name__=='__main__':
    unittest.main()
