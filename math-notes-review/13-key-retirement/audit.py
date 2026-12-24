"""Offline audit of the renewal game. Run with python3 -B audit.py -v.

The reference game sees labeled objects, calendar observations and deadlines.
It does not use the interval cuts, cyclic allocation or compressed-state DP.
All calendar days in this file are one-based.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate, product
from unittest import TestCase, main

from retirement import (augment, batches, guarantee, outage_sets, preview_rate,
                        schedule, uniform, verify, worst)


def histories(cap, f):
    """Enumerate the admissible histories directly by binary availability."""
    live = [i for i,c in enumerate(cap,1) if c]
    return tuple(tuple(i for i,lost in zip(live,bits) if lost)
                 for bits in product((0,1),repeat=len(live)) if sum(bits)<=f)


def object_game(cap, L, N, f, w):
    """Return minimax cost and independent prefix minima, or None if unsafe.

    A single action must work for all histories with the same observed
    prefix. Each action explicitly identifies a subset of the N objects.
    The cost takes a maximum over disclosures and a minimum over safe
    actions. For each path and day we *also* minimize the prefix cost over
    every safe policy, including those with suboptimal total cost. These
    separate minima need not a priori be attained by a single policy.
    """
    choices = tuple(product((0,1),repeat=N))

    @lru_cache(None)
    def game(t, ages, worlds):
        if t > len(cap):
            return 0, {loss: () for loss in worlds}
        classes = {}
        for loss in worlds:
            seen = tuple(i for i in loss if i<=t+w)
            classes.setdefault(seen,[]).append(loss)
        cost, prefixes = 0, {}
        for seen,group in classes.items():
            available = 0 if t in seen else cap[t-1]
            best = None
            for action in choices:
                jobs = sum(action)
                if jobs > available:
                    continue
                after = tuple(0 if done else age+1
                              for age,done in zip(ages,action))
                if max(after)>=L:
                    continue
                child = game(t+1,after,tuple(group))
                if child is None:
                    continue
                val, vectors = child
                if best is None or jobs+val < best:
                    best = jobs+val
                for loss,tail in vectors.items():
                    vec = (jobs,) + tuple(jobs+x for x in tail)
                    if loss in prefixes:
                        vec = tuple(map(min,prefixes[loss],vec))
                    prefixes[loss] = vec
            if best is None:
                return None
            cost = max(cost,best)
        return cost, prefixes

    result = game(1,(0,)*N,histories(cap,f))
    game.cache_clear()
    return result


def game_cases():
    for cap in product(range(3),repeat=4):
        for L,N,f in product((2,3,4),(1,2),(0,1)):
            for w in range(L):
                yield cap,L,N,f,w
    # Extra edge cases include deadlines beyond the horizon, spare capacity,
    # multi-outage ambiguity, zero-capacity days and three labeled objects.
    for cap,L,N,f in (
            ((0,0,0),4,2,3), ((1,2,3,1),1,1,0),
            ((1,1,1,1,1),3,1,2), ((3,0,2,2,1,3),4,3,1),
            ((0,1,4,2,0,1),3,2,1), ((2,1,2,2,2,1),4,3,2),
            ((1,1,1,1,1,1,1),5,3,2), ((2,2,2,2,2,2),3,3,1)):
        for w in range(L+1):
            yield cap,L,N,f,w


def dp_cases():
    for cap in ((1,)*8, (2,0,3,1,3,0,2,4), (0,6,1,2,4,3,1,0),
                (1,0,1,1,0,1,1,1), (9,4,1,8,5,2,4,7)):
        for L in (2,3,4,5,6):
            for f in range(1,min(L,4)):
                # Cohort sizes chosen by direct enumeration of residuals.
                bound = min(sum(c for j,c in enumerate(cap[i:i+L],i+1)
                                if j not in loss)
                            for loss in histories(cap,f)
                            for i in range(len(cap)-L+1))
                if bound:
                    for N in sorted({1,(bound+1)//2,bound}):
                        yield cap,L,N,f


def uniform_cases():
    for T in range(1,10):
        for L in range(1,min(6,T)+1):
            for c in (1,2,3):
                for f in range(min(L,3)):
                    for N in range(1,c*(L-f)+1):
                        yield T,L,N,c,f


class GameTests(TestCase):
    def check_plan(self, plan, cap, L, N, loss):
        self.assertEqual(len(plan.moves),len(cap))
        self.assertTrue(verify(plan.moves,cap,L,N,loss))
        # Expand each cyclic batch into distinct object identities.
        last = [0]*N
        allocation = list(batches(plan.moves,N))
        self.assertEqual(len(allocation),len(cap))
        for day,(first,q) in enumerate(allocation,1):
            self.assertEqual(q,plan.moves[day-1])
            self.assertTrue(0<=first<N)
            self.assertLessEqual(q,0 if day in loss else cap[day-1])
            renewed = {(first+j)%N for j in range(q)}
            self.assertEqual(len(renewed),q)
            for i in renewed:
                last[i] = day
            self.assertLess(day-min(last),L)

    def test_labeled_minimax_and_all_prefixes(self):
        for cap,L,N,f,w in game_cases():
            args = cap,L,N,f,w
            reference = object_game(*args)
            if reference is None:
                with self.assertRaises(ValueError,msg=args):
                    schedule(*args)
                with self.assertRaises(ValueError,msg=args):
                    worst(*args)
                continue
            cost, prefixes = reference
            peak, witness = worst(*args)
            self.assertEqual(peak,cost,args)
            self.assertIn(witness,prefixes)
            totals, choices = {}, {}
            for loss,vector in prefixes.items():
                plan = schedule(*args,loss)
                self.check_plan(plan,cap,L,N,loss)
                totals[loss] = plan.total
                self.assertEqual(tuple(accumulate(plan.moves)),vector,(args,loss))
                for t,move in enumerate(plan.moves,1):
                    key = t,tuple(i for i in loss if i<=t+w)
                    self.assertEqual(choices.setdefault(key,move),move,(args,loss))
            self.assertEqual(max(totals.values()),cost,args)
            self.assertEqual(totals[witness],cost,args)

    def test_trimming_and_first_bottleneck(self):
        for cap in product((0,1,3),repeat=4):
            for f in (0,1,2,4,6):
                worlds = histories(cap,f)
                self.assertCountEqual(outage_sets(cap,f),worlds)
                for L in range(1,6):
                    alternatives = [(sum(cap[t-1] for t in range(i,i+L)
                                         if t not in loss),i)
                                    for i in range(1,len(cap)+2-L) for loss in worlds]
                    answer = min(alternatives,default=(None,None))
                    self.assertEqual(guarantee(cap,L,f),answer,(cap,L,f))

    def test_dp_witness_and_more_information(self):
        for cap,L,N,f in dp_cases():
            worlds = histories(cap,f)
            prev = {loss:len(cap)*N for loss in worlds}
            for w in (*range(L),len(cap)+5):
                args = cap,L,N,f,w
                totals = {loss:schedule(*args,loss).total for loss in worlds}
                value, witness = worst(*args)
                self.assertIn(witness,totals)
                self.assertEqual(totals[witness],value,args)
                self.assertEqual(max(totals.values()),value,args)
                for loss in totals:
                    self.assertLessEqual(totals[loss],prev[loss],(args,loss))
                if w==0:
                    self.assertEqual(value,totals[()],args)
                if w>=L-1:
                    for loss in worlds:
                        realized = tuple(0 if i in loss else c
                                         for i,c in enumerate(cap,1))
                        self.assertEqual(totals[loss],schedule(realized,L,N).total)
                prev = totals

    def test_preview_can_move_worst_case_off_clean_path(self):
        cap = (1,)*5
        self.assertEqual([worst(cap,3,1,2,w)[0] for w in range(3)],[3,2,2])
        self.assertEqual(schedule(cap,3,1,2,1).moves,(0,0,1,0,0))
        self.assertEqual(schedule(cap,3,1,2,1,(2,)).moves,(1,0,0,1,0))

    def test_cuts_by_all_indistinguishable_completions(self):
        for cap,L,N,f in (((1,)*7,4,2,2), ((2,3,1,4,0,2,2),4,3,1),
                          ((0,3,2,3,1,2),3,2,1), ((2,)*4,1,2,0)):
            worlds = histories(cap,f)
            for w,loss in product(range(L+1),worlds):
                plan = schedule(cap,L,N,f,w,loss)
                A = (0,*accumulate(plan.moves))
                self.assertEqual(len(plan.cuts),len(cap))
                for t,e in enumerate(plan.cuts,1):
                    if A[t]==A[t-1]:
                        self.assertEqual(e,0)
                        continue
                    self.assertTrue(1<=e-L+1<=t<=e<=len(cap))
                    seen = tuple(i for i in loss if i<=t+w)
                    floor = min(sum(cap[i-1] for i in range(t+1,e+1) if i not in p)
                                for p in worlds if tuple(i for i in p if i<=t+w)==seen)
                    self.assertEqual(A[t]-A[e-L],N-floor)
                end, total = 0,0
                for start,t,q in plan.critical:
                    self.assertTrue(end<start<=t<=len(cap))
                    self.assertEqual(start,plan.cuts[t-1]-L+1)
                    self.assertEqual(q,A[t]-A[start-1])
                    self.assertGreater(q,0)
                    total += q
                    end = t
                self.assertEqual(total,plan.total)


def known_calendar_cost(cap,L,N,loss):
    """Offline reference. Fill the next uncovered window from right to left.

    Moving a new job later inside the current window weakly increases its
    coverage of every later window. Earlier windows are already covered by
    jobs that are never moved.
    """
    q = [0]*len(cap)
    for end in range(L,len(cap)+1):
        need = N-sum(q[end-L:end])
        for t in range(end,end-L,-1):
            if need <= 0:
                break
            if t not in loss:
                extra = min(need,cap[t-1]-q[t-1])
                q[t-1] += extra
                need -= extra
        if need>0:
            raise AssertionError("infeasible test calendar")
    return sum(q)


def cycle_rate(L,N,c,f,w):
    """Maximize the clean reward per day over all possible block lengths.

    A block closing at d sees the next w normal days. Its remaining tail
    can suffer any subset of the f outages. Enumerate these explicitly.
    """
    options = []
    for d in range(1,L+1):
        tail = (0,)*min(w,L-d)+(c,)*max(0,L-d-w)
        residual = min(c*(L-d-len(p)) for p in histories(tail,f))
        options.append((Fraction(N-residual,d),d))
    return max(options)


class UniformTests(TestCase):
    def test_three_finite_formulas(self):
        for T,L,N,c,f in uniform_cases():
            cap = (c,)*T
            worlds = histories(cap,f)
            clean = known_calendar_cost(cap,L,N,())
            offline = max(known_calendar_cost(cap,L,N,p) for p in worlds)
            causal = max(schedule(cap,L,N,f,0,p).total for p in worlds)
            self.assertEqual(uniform(T,L,N,c,f),(clean,offline,causal),(T,L,N,c,f))
            self.assertLessEqual(clean,offline)
            self.assertLessEqual(offline,causal)

    def test_long_run_rate_against_all_block_lengths(self):
        for L,c in product(range(1,8),(1,2,4)):
            for f in range(L):
                for N in range(1,c*(L-f)+1):
                    prev = c
                    for w in range(L+2):
                        args = L,N,c,f,w
                        rate,_ = cycle_rate(*args)
                        self.assertEqual(preview_rate(*args),rate,args)
                        self.assertLessEqual(rate,prev)
                        self.assertGreaterEqual(rate,Fraction(N,L))
                        prev = rate

    def test_rate_on_long_calendars(self):
        for L,N,c,f in ((3,1,1,2),(6,6,2,2),(6,4,1,2),(5,8,3,2),
                        (7,9,2,1),(4,7,2,0)):
            for w in range(L+1):
                rate,d = cycle_rate(L,N,c,f,w)
                for T in (31,120):
                    cap = (c,)*T
                    clean = schedule(cap,L,N,f,w).total
                    peak,_ = worst(cap,L,N,f,w)
                    # Fit complete repeated blocks, leaving their last
                    # deadline inside the horizon. Each outage can reduce
                    # the clean residual at no more than w previous days.
                    blocks = 1+(T-L)//d
                    self.assertLessEqual(blocks*d*rate,clean)
                    self.assertLessEqual(clean,rate*T)
                    self.assertLessEqual(clean,peak)
                    self.assertLessEqual(peak,rate*T+c*f*w)


class AugmentationTests(TestCase):
    def test_service_augmentation_by_enumeration(self):
        # Independently maximize support for each retrofit by looking at
        # all actual outages, including those on newly opened days.
        @lru_cache(None)
        def support(calendar,L,f):
            return min(sum(calendar[t-1] for t in range(i,i+L) if t not in p)
                       for p in histories(calendar,f)
                       for i in range(1,len(calendar)+2-L))

        for cap in product(range(3),repeat=4):
            C = max(cap)
            for L,f in product((2,3,4),range(3)):
                if any(cap[i:i+L].count(C)<f for i in range(len(cap)+1-L)):
                    with self.assertRaises(ValueError):
                        augment(cap,L,1,f)
                    continue
                upgrades = list(product(*(range(c,C+1) for c in cap)))
                costs = [(support(u,L,f),sum(u)-sum(cap)) for u in upgrades]
                for N in range(1,C*(L-f)+2):
                    optimum = min((q for k,q in costs if k>=N),default=None)
                    if optimum is None:
                        with self.assertRaises(ValueError):
                            augment(cap,L,N,f)
                    else:
                        delta = augment(cap,L,N,f)
                        upgraded = tuple(a+b for a,b in zip(cap,delta))
                        self.assertEqual(len(delta),len(cap))
                        self.assertIn(upgraded,upgrades)
                        self.assertGreaterEqual(support(upgraded,L,f),N)
                        self.assertEqual(sum(delta),optimum,(cap,L,N,f))


class BoundaryTests(TestCase):
    def test_no_deadline(self):
        self.assertEqual(guarantee((0,0),3,4),(None,None))
        self.assertEqual(worst((0,0),3,999,4,8),(0,()))
        self.assertEqual(uniform(2,3,999,0,4),(0,0,0))
        plan = schedule((0,0),3,999,4,8)
        self.assertEqual((plan.moves,plan.critical,plan.cuts),((0,0),(),(0,0)))

    def test_invalid_game_parameters_and_histories(self):
        cap = (3,0,3,3)
        for args in (((),2,1,0,0), ((2,-1),2,1,0,0), ((True,),1,1,0,0),
                     (cap,0,1,0,0), (cap,2,0,0,0), (cap,2,1,-1,0),
                     (cap,2,1,0,-1), (cap,2,1.5,0,0), (cap,2,1,0,1.0)):
            for rule in (schedule,worst):
                with self.assertRaises(ValueError):
                    rule(*args)
        for loss in ((0,),(5,),(2,),(1,3),(True,),(-1,)):
            with self.assertRaises(ValueError):
                schedule(cap,3,1,1,0,loss)
        with self.assertRaises(ValueError):
            uniform(7,3,1,1,3)
        with self.assertRaises(ValueError):
            preview_rate(3,3,1,1,0)

    def test_snapshot_against_subset_enumeration(self):
        from snapshot import miss, minimum
        from itertools import combinations
        for n in range(1,10):
            for k in range(1,n+1):
                values=[]
                for m in range(n+1):
                    subsets=list(combinations(range(n),m))
                    clean=sum(all(i>=k for i in row) for row in subsets)
                    values.append(Fraction(clean,len(subsets)))
                    self.assertEqual(miss(n,k,m),values[-1])
                self.assertEqual(minimum(n,k),next(i for i,v in enumerate(values)
                                                     if v<=Fraction(1,20)))

    def test_iterator_outage_certificate(self):
        self.assertFalse(verify((2,0,2,0),(2,1,3,2),2,2,iter([3])))

    def test_invalid_certificates(self):
        cap = (2,1,3,2)
        self.assertTrue(verify((2,0,2,0),cap,2,2))
        self.assertFalse(verify((2,0,2,0),cap,2,2,(1,)))
        for moves in ((2,0,2), (2,0,1,1), (2,0,3,0), (2,2,1,1),
                      (2,0,2,-1), (2,0,2,1.0)):
            self.assertFalse(verify(moves,cap,2,2))
        for moves in ((-1,),(0,3)):
            with self.assertRaises(ValueError):
                list(batches(moves,2))


if __name__ == '__main__':
    main()
