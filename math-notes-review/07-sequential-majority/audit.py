"""Independent small-population tests, using full ordered words and exact arithmetic."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import unittest

from majority import Problem, evaluate
from study import EXAMPLE, TARGETS, frontier, sample_law


def word_score(words,threshold):
    """Use every complete binary word, outputting a fair coin on a tie."""
    errors = reads = 0
    stops = [0]*len(threshold)
    for w in words:
        total = 0
        for t in range(len(w)+1):
            if abs(total) > threshold[t]:
                reads += t
                stops[t] += 1
                errors += 1 if total == 0 else (2 if total*sum(w) < 0 else 0)
                break
            total += w[t]
    return Q(errors,2*len(words)),Q(reads,len(words)),tuple(Q(x,len(words)) for x in stops)


def full_tree(words,price,t=0):
    """Unnormalized unrestricted prefix tree cost without folding or thresholds."""
    if not words:
        return Q(0)
    pos = sum(sum(w)>0 for w in words)
    if t == len(words[0]):
        return Q(0)
    a = [w for w in words if w[t] == 1]
    b = [w for w in words if w[t] == -1]
    return min(Q(pos),Q(len(words)-pos),
               price*len(words)+full_tree(a,price,t+1)+full_tree(b,price,t+1))


def close_forms(n,d):
    for t in range(n+1):
        K = (n+d)//2
        loss2 = 0
        for r in range(t+1):
            if r <= K and t-r <= n-K and 2*r <= t:
                loss2 += comb(K,r)*comb(n-K,t-r)*(1 if 2*r == t else 2)
        yield Q(loss2,2*comb(n,t))


def away(n,m,t,s):
    """Given |S_t|=s and S_n=m, compute Pr(|S_{t+1}|=s+1)."""
    if s == 0:
        return Q(1)
    counts = good = 0
    for x in (s,-s):
        needed = (n+m-t-x)//2
        if not 0 <= needed <= n-t:
            continue
        ways = comb(n-t,needed)
        counts += ways
        good += ways*(needed if x>0 else n-t-needed)
    return Q(good,counts*(n-t)) if counts else None


class Checks(unittest.TestCase):
    def test_every_word(self):
        for n in (1,3,5,7,9):
            groups = {m:[] for m in range(-n,n+1,2)}
            for w in product((-1,1),repeat=n):
                groups[sum(w)].append(w)
            for d in range(1,n+1,2):
                p = Problem(n,d)
                for eps in (Q(0),Q(1,10),Q(1,100),Q(1,2)):
                    rule = p.design(eps)
                    for m,words in groups.items():
                        for pol in (rule.early,rule.late):
                            stats = word_score(words,pol.threshold)
                            self.assertEqual(stats,evaluate(n,m,pol.threshold))
                            if abs(m) == d:
                                self.assertEqual(stats[:2],(pol.error,pol.mean))
                            if abs(m) >= d:
                                self.assertLessEqual(stats[0],pol.error)
                                self.assertLessEqual(stats[1],pol.mean)

    def test_unrestricted_dual(self):
        for n in (1,3,5,7,9):
            for d in range(1,n+1,2):
                words = [w for w in product((-1,1),repeat=n) if abs(sum(w)) == d]
                p = Problem(n,d)
                for target in TARGETS+(Q(1,2),):
                    rule = p.design(target)
                    dual = full_tree(words,rule.cost)/len(words)
                    for pol in (rule.early,rule.late):
                        self.assertEqual(dual,pol.error+rule.cost*pol.mean)
                    self.assertEqual(dual,target+rule.cost*rule.mean)
                    self.assertEqual(rule.mean,(dual-target)/rule.cost)

    def test_fixed_lengths(self):
        for n in (1,5,9,15,25):
            for d in range(1,n+1,2):
                p = Problem(n,d)
                err = list(close_forms(n,d))
                self.assertEqual([Q(v,p.scale) for v in p.fixed],err[:len(p.fixed)])
                for e in TARGETS+(Q(0),Q(1,2)):
                    count,i,j,w,goal = p.fixed_design(e)
                    self.assertEqual(count,next(k for k,x in enumerate(err) if x<=e))
                    values = [Q(count)]
                    for x,ex in enumerate(err):
                        for y,ey in enumerate(err):
                            if ex >= e >= ey and ex > ey:
                                values.append(x+(ex-e)*(y-x)/(ex-ey))
                    self.assertEqual(goal,min(values))
                    self.assertEqual((1-w)*err[i]+w*err[j],e)

    def test_away_monotonicity(self):
        for n in range(1,34,2):
            for t in range(n):
                for s in range(t%2,t+1,2):
                    vals = [away(n,m,t,s) for m in range(1,n+1,2)]
                    supported = [x for x in vals if x is not None]
                    self.assertEqual(supported,sorted(supported))

    def test_zero_error_and_thresholds(self):
        for n in range(1,26,2):
            for d in range(1,n+1,2):
                p = Problem(n,d)
                z = p.design(Q(0))
                self.assertEqual(z.mean,Q((p.l+1)*(n+1),p.k+1))
                self.assertEqual(len(p.fixed)-1,n-d+1)
                for e in TARGETS+(Q(0),Q(1,2)):
                    rule = p.design(e)
                    for pol in (rule.early,rule.late):
                        for t,v in enumerate(pol.threshold):
                            if v != -1:
                                self.assertTrue(0 <= v <= min(t,n-d-t))
                                self.assertEqual(v%2,t%2)

    def test_supporting_segments(self):
        for n,d in [(5,1),(7,3),(13,3),(31,7)]:
            p = Problem(n,d)
            last_mean,last_err,last_cost = Q(0),Q(1,2),Q(2)
            for _,_,a,x,b,y,c,*_ in frontier(n,d):
                self.assertEqual((last_mean,last_err),(a,x))
                self.assertLess(c,last_cost)
                self.assertEqual((p.solve(c).mean,p.solve(c,True).mean),(a,b))
                self.assertEqual(x+c*a,y+c*b)
                self.assertEqual(p.design((x+y)/2).mean,(a+b)/2)
                last_mean,last_err,last_cost = b,y,c
            self.assertEqual(last_err,0)

    def test_example(self):
        n,d,eps = EXAMPLE
        p = Problem(n,d)
        r = p.design(eps)
        self.assertEqual(r.error,eps)
        changed = [t for t in range(n+1) if r.early.threshold[t]!=r.late.threshold[t]]
        self.assertEqual(changed,[21])
        pos = sample_law(p,r,d)
        self.assertEqual(pos,sample_law(p,r,-d))
        self.assertEqual(pos[:2],(eps,r.mean))
        self.assertGreater(sample_law(p,r,1)[0],Q(46,100))


if __name__ == "__main__":
    unittest.main(verbosity=2)

