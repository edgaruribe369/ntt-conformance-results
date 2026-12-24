"""Independent checks of the discrete minimax solver and critical-budget formulas.

Run with python3 -B audit.py -v. No numerical package or external data required.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import log2, sqrt
from unittest import TestCase, main

from checkpoint import (beta, fixed, fixed_limit, layers, lower_error, phi,
                        solve, uncapped, upper_error)


def slot_oracle(c, r):
    """Minimize worst elapsed time, with a decision at each compute boundary.

    Remaining work includes volatile progress. A positive writing counter
    means that this save request was already charged. The environment can
    interrupt any exposed slot. Recovery is deterministic and unexposed.
    None as the credit count means there is no write limit.
    """
    @lru_cache(None)
    def elapsed(n, h, b, progress=0, writing=0):
        if n == 0:
            return 0
        if writing:
            if writing == 1:
                success = elapsed(n-progress, h, b)
            else:
                success = elapsed(n, h, b, progress, writing-1)
        elif progress+1 == n:
            success = 0
        else:
            success = elapsed(n, h, b, progress+1)
        if h:
            success = max(success, r+elapsed(n, h-1, b))
        cost = 1+success
        if not writing and progress and (b is None or b > 0):
            remaining = None if b is None else b-1
            cost = min(cost, elapsed(n, h, remaining, progress, c))
        return cost
    return elapsed


def compositions(n):
    """All ordered positive partitions via optional cuts between work slots."""
    for mask in range(1 << (n-1)):
        ends = [0] + [j for j in range(1, n) if mask >> (j-1) & 1] + [n]
        yield tuple(y-x for x, y in zip(ends, ends[1:]))


def fixed_exhaustive(n, c, h, r):
    """Enumerate plans and ways to distribute h failures over their segments.

    For time and write count within a chosen segment, a last-slot strike
    dominates any earlier strike. The maximizers of these two quantities
    need not be the same. Return all (peak attempts, slack, save count).
    """
    for lengths in compositions(n):
        m = len(lengths)-1
        losses = [k+r+(c if j < m else 0) for j, k in enumerate(lengths)]
        peak, slack = 0, 0
        for targets in combinations_with_replacement(range(m+1), h):
            peak = max(peak, m+sum(i < m for i in targets))
            slack = max(slack, m*c+sum(losses[i] for i in targets))
        yield peak, slack, m


def paths(n, c, h, b, r, policies, events):
    """Yield (elapsed slots, write attempts, failures) for every policy history.

    Deliberately do not cache. Each different interrupted slot is a separate
    outgoing branch, even when the next state is identical.
    """
    k = policies[b][h][n]
    if not 1 <= k <= n or (k < n and b == 0):
        raise AssertionError(('illegal first move', n, h, b, k))
    save = (k < n)
    length = k+(c if save else 0)
    if save:
        for dt, attempts, faults in paths(n-k, c, h, b-1, r, policies, events):
            yield length+dt, 1+attempts, faults
    else:
        yield n, 0, 0
    if not h:
        return
    for j in range(1, length+1):
        # A failure on compute slot k still precedes the write request.
        spent = int(j > k)
        if save and j <= k:
            events.add('before write')
        if spent:
            events.add('last save slot' if j == length else 'partial write')
            if j == k+1:
                events.add('first save slot')
        if not save and j == n:
            events.add('last compute slot')
        for dt, attempts, faults in paths(n, c, h-1, b-spent, r, policies, events):
            yield j+r+dt, spent+attempts, 1+faults


def one_failure_slack(n, c, b, r):
    """Invert the sum of declining work capacities on a nominal path."""
    for slack in range(n+r+1):
        for m in range(min(n-1, b)+1):
            caps = [slack-r-j*c for j in range(1, m+1)] + [slack-r-m*c]
            if min(caps) >= 1 and sum(caps) >= n:
                return slack
    raise AssertionError('direct finish should always be feasible')


class DiscreteTests(TestCase):
    def test_domain(self):
        bad = ((-1,1,1,1,0), (2,0,1,1,0), (1,1,-1,1,0),
               (4,1,2,-1,0), (1,2,3,4,-1), (1,1,0.0,0,0),
               (True,1,1,1,1))
        for args in bad:
            for rule in (solve, fixed):
                with self.assertRaises(ValueError):
                    rule(*args)
        with self.assertRaises(ValueError):
            list(layers(1,0,1,1))

    def test_degenerate_states(self):
        for c, h, b, r in product((1,4), range(5), range(6), (0,3)):
            self.assertEqual(solve(0,c,h,b,r), (0,0))
            self.assertEqual(fixed(0,c,h,b,r), (0,0))
            self.assertEqual(solve(1,c,h,b,r), (h*(1+r),1))
            self.assertEqual(solve(13,c,0,b,r), (0,13))
            self.assertEqual(solve(13,c,h,0,r), (h*(13+r),13))

    def test_slot_minimax(self):
        for c, r in product((1,2,4), (0,3)):
            elapsed = slot_oracle(c, r)
            for b, costs, _ in layers(10,c,4,6):
                for h, n in product(range(5), range(11)):
                    slack = costs[h][n]+(h*r if n else 0)
                    self.assertEqual(slack+n, elapsed(n,h,b), (c,r,h,b,n))

    def test_every_policy_path(self):
        events, count = set(), 0
        for n, c, h, b, r in product((1,4,8,11), (1,2,3), range(4),
                                      (0,1,2,4), (0,2)):
            table = list(layers(n,c,h,b,decisions=True))
            actions = [row[2] for row in table]
            slack, k = solve(n,c,h,b,r)
            self.assertEqual(k, actions[b][h][n])
            peak = 0
            for elapsed, attempts, faults in paths(n,c,h,b,r,actions,events):
                count += 1
                self.assertLessEqual(attempts,b)
                self.assertLessEqual(faults,h)
                self.assertLessEqual(elapsed,n+slack)
                peak = max(peak,elapsed)
            self.assertEqual(peak,n+slack)
        self.assertEqual(events, {'first save slot','partial write',
                                  'last save slot','last compute slot','before write'})
        self.assertGreater(count,10000)

    def test_fixed_schedule_enumeration(self):
        for n,c,h,r in product(range(1,9), (1,3), range(4), (0,2)):
            options = list(fixed_exhaustive(n,c,h,r))
            for b in range(8):
                want = min((s,m) for peak,s,m in options if peak <= b)
                self.assertEqual(fixed(n,c,h,b,r),want)
                self.assertLessEqual(solve(n,c,h,b,r)[0],want[0])

    def test_one_failure_capacity(self):
        for n,c,b,r in product((2,9,19,41,90), (1,2,7), (0,1,4,8,11), (0,3)):
            self.assertEqual(solve(n,c,1,b,r)[0],one_failure_slack(n,c,b,r))
        self.assertEqual(solve(90,2,1,8,3)[0],23)
        self.assertEqual(fixed(90,2,1,8,3)[0],30)

    def test_unlimited_admission(self):
        for c in (1,2,5):
            oracle = slot_oracle(c,0)
            for n,h in product(range(1,14),range(5)):
                answer = uncapped(n,c,h)
                self.assertEqual(answer+n,oracle(n,h,None))
                self.assertEqual(answer,solve(n,c,h,n-1+h)[0])
            self.assertEqual(uncapped(0,c,3),0)

    def test_all_moves_against_full_segment_search(self):
        # No monotone cursor or two-candidate shortcut in this reference.
        for c in (1,3,9):
            prev = None
            for b, row, action in layers(57,c,6,13,decisions=True):
                for h,n in product(range(1,7),range(1,58)):
                    candidates = {n:n+row[h-1][n]}
                    if b:
                        for k in range(1,n):
                            candidates[k] = c+max(prev[h][n-k],k+prev[h-1][n])
                    self.assertEqual(row[h][n],min(candidates.values()))
                    self.assertEqual(row[h][n],candidates[action[h][n]])
                prev = row

    def test_monotonicity_and_storage(self):
        for c in (1,4):
            stream = list(layers(120,c,5,17))
            for b, row, move in stream:
                self.assertIsNone(move)
                for h in range(1,6):
                    for n in range(1,121):
                        self.assertTrue(0 <= row[h][n]-row[h][n-1] <= h)
                        self.assertLessEqual(row[h-1][n],row[h][n])
                        if b:
                            self.assertLessEqual(row[h][n],stream[b-1][1][h][n])
                        else:
                            self.assertEqual(row[h][n],h*n)


class ContinuumTests(TestCase):
    def test_plateau_constants(self):
        self.assertEqual(beta(0), 0)
        self.assertAlmostEqual(beta(2), (sqrt(2)+sqrt(10))/2)
        for h in range(1, 101):
            z = beta(h)
            self.assertAlmostEqual(z*(z-beta(h-1)), 2, places=11)
            self.assertLessEqual(sqrt(2*h), z)
            self.assertLess(z, 2*sqrt(h))

    def test_branches_and_domain(self):
        for h,a in ((1,0), (2,-1), (-1,1)):
            with self.assertRaises(ValueError):
                phi(h,a)
        with self.assertRaises(NotImplementedError):
            phi(3,2)
        for h in range(16):
            for a in (.01,.25,.75,1,sqrt(2)):
                self.assertAlmostEqual(phi(h,a), h/a+h*a/(h+1))
            for a in (beta(h) or 1,beta(h)+.1,100):
                self.assertEqual(phi(h,a),beta(h))

    def test_two_fault_characteristic(self):
        # Along s=1+t at t=3/2 the exact initial capacity is 9/8.
        # The one-fault branch has just saturated. Integrate the resulting
        # ODE with classical RK4, independently of the implicit root in phi.
        def f(t,y):
            return 1+t-sqrt(2*y)
        t, y, dt = 1.5, 9/8, 1/512
        for stop in (1.5,1.75,2,3,5,8,14,24,48):
            while t < stop:
                k1 = dt*f(t,y)
                k2 = dt*f(t+dt/2,y+k1/2)
                k3 = dt*f(t+dt/2,y+k2/2)
                k4 = dt*f(t+dt,y+k3)
                y += (k1+2*k2+2*k3+k4)/6
                t += dt
            self.assertAlmostEqual(phi(2,t/sqrt(y)), (1+t)/sqrt(y), places=10)

    def test_contact_orders(self):
        # Moderate distances keep the gap large enough for binary64.
        for h,nu in ((1,2), (2,(5+sqrt(5))/2)):
            z = beta(h)
            gap = [phi(h,z-2**(-k))-z for k in (6,7,8)]
            slopes = [log2(x/y) for x,y in zip(gap,gap[1:])]
            self.assertLess(abs(slopes[1]-nu),.01)
            self.assertLess(abs(slopes[1]-nu),abs(slopes[0]-nu))

    def test_fixed_and_adaptive_curves(self):
        for h in (1,2):
            last = float('inf')
            for k in range(1,401):
                a = k/100
                value = phi(h,a)
                self.assertLessEqual(value, last+1e-14)
                self.assertLessEqual(value, fixed_limit(h,a)+1e-14)
                self.assertGreaterEqual(value, beta(h)-1e-14)
                last = value
        # The finite repeated-list problem converges by direct optimization.
        for h in range(5):
            for a in (.5,1,1.5,2,4):
                L = 1024
                val = fixed(L**2,1,h,int(a*L))[0]
                self.assertAlmostEqual(val/L, fixed_limit(h,a), delta=.075)

    def test_finite_enclosures(self):
        # Compare both shifted integer budgets at exactly the same work.
        for c in (1,2,7):
            rows = [row for _,row,_ in layers(144,c,4,40)]
            for h in range(1,5):
                a_minus = h+1
                a_plus = sum(1+1/c+j/4-1/(2*j+2) for j in range(1,h+1))
                self.assertEqual(a_minus,lower_error(h))
                self.assertAlmostEqual(a_plus,upper_error(h,c))
                for n,t in product((1,2,5,13,31,72,144), range(1,37)):
                    a = t*sqrt(c/n)
                    lower = rows[t+h][h][n]-c*a_plus
                    upper = rows[t-1][h][n]+c*a_minus
                    self.assertLessEqual(lower,upper)
                    if h>2 and sqrt(2)<a<beta(h):
                        continue
                    center = sqrt(c*n)*phi(h,a)
                    self.assertLessEqual(lower,center+1e-10)
                    self.assertLessEqual(center,upper+1e-10)


if __name__ == '__main__':
    main()
