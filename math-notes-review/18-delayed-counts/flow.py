"""Sharp quota decisions under two crossing families of count intervals.

Only Python standard library. See flow.tex. Integer ranges are inclusive.
Run python3 -B flow.py to compare with brute-force enumeration.
"""
from collections import deque
from itertools import product
from random import Random


class Network:
    """Residual edge j has reverse j xor 1. Parallel arcs are allowed."""
    def __init__(self, n):
        self.adj = [[] for _ in range(n)]
        self.dst, self.cap = [], []

    def add(self, u, v, cap, undo=0):
        j = len(self.cap)
        self.dst.extend((v, u))
        self.cap.extend((cap, undo))
        self.adj[u].append(j)
        self.adj[v].append(j + 1)
        return j

    def augment(self, s, t, limit):
        sent = 0
        while sent < limit:
            via = [-1] * len(self.adj)
            via[s] = -2
            queue = deque([s])
            while queue and via[t] == -1:
                u = queue.popleft()
                for j in self.adj[u]:
                    v = self.dst[j]
                    if self.cap[j] and via[v] == -1:
                        via[v] = j
                        queue.append(v)
            if via[t] == -1:
                break
            amount = limit - sent
            v = t
            while v != s:
                j = via[v]
                amount = min(amount, self.cap[j])
                v = self.dst[j ^ 1]
            v = t
            while v != s:
                j = via[v]
                self.cap[j] -= amount
                self.cap[j ^ 1] += amount
                v = self.dst[j ^ 1]
            sent += amount
        return sent

    def reachable(self, s):
        seen = {s}
        queue = deque([s])
        while queue:
            for j in self.adj[queue.popleft()]:
                if self.cap[j] and self.dst[j] not in seen:
                    seen.add(self.dst[j])
                    queue.append(self.dst[j])
        return seen


def feasible(n, edges):
    """Lower-bound circulation. Return one integral flow or None."""
    g = Network(n + 2)
    balance = [0] * n
    for u, v, lo, hi in edges:
        g.add(u, v, hi-lo)
        balance[u] -= lo
        balance[v] += lo
    need = 0
    for u, value in enumerate(balance):
        if value > 0:
            g.add(n, u, value)
            need += value
        elif value < 0:
            g.add(u, n+1, -value)
    if g.augment(n, n+1, need) != need:
        return None
    return [lo + g.cap[2*j+1] for j, (_, _, lo, _) in enumerate(edges)]


def minimize(n, edges, flow, k):
    """Reroute as much of edge k as possible without using it."""
    u, v, lo, _ = edges[k]
    if flow[k] == lo:
        return flow
    g = Network(n)
    for j, (a, b, l, h) in enumerate(edges):
        if j == k:
            g.add(a, b, 0)
        else:
            g.add(a, b, h-flow[j], flow[j]-l)
    reduced = g.augment(u, v, flow[k]-lo)
    x = [l + g.cap[2*j+1] for j, (_, _, l, _) in enumerate(edges)]
    x[k] = flow[k]-reduced
    return x


def decide(confirmed, quota, missing, worker, classes=None, total=None):
    """Return status, possible completions and a sharp shortage certificate.

    confirmed and quota are class vectors. missing[w][i] counts unidentified
    binary outcomes on worker w in class i. worker[w], optional classes[i],
    and optional total bound *successes among the missing outcomes only*.
    A pair of integer endpoints describes a closed interval. Input shape
    mistakes or negative capacities raise ValueError. Impossible intervals
    and contradictory evidence yield status 'inconsistent'. Matrix witnesses
    are counts of successful missing slots per worker and class.
    """
    f, q = tuple(confirmed), tuple(quota)
    m = tuple(tuple(row) for row in missing)
    W, D = len(m), len(q)
    rows, cols = range(W), range(D)
    if (not D or len(f) != D or any(len(row) != D for row in m)
            or any(type(x) is not int or x < 0 for x in f+q)
            or any(type(x) is not int or x < 0 for row in m for x in row)):
        raise ValueError('nonnegative integer class vectors and rectangular capacities required')
    sizes = tuple(map(sum, m))
    rooms = tuple(sum(row[i] for row in m) for i in cols)

    def bounds(pairs, limits):
        if pairs is None:
            return tuple((0, t) for t in limits)
        pairs = tuple(tuple(p) for p in pairs)
        if len(pairs) != len(limits) or any(len(p) != 2 or any(type(z) is not int for z in p) for p in pairs):
            raise ValueError('one pair of integer endpoints per margin required')
        return tuple((max(0, l), min(h, t)) for (l, h), t in zip(pairs, limits))

    a = bounds(worker, sizes)
    c = bounds(classes, rooms)
    A, B = bounds(None if total is None else [total], [sum(sizes)])[0]
    bad = dict(status='inconsistent', passing=None, failing=None, closest=None,
               deficit=None, cut=None, minimum=None)
    if any(l > h for l, h in a+c+((A, B),)):
        return bad

    # Nodes 0, 1, then workers, then classes.
    n = W+D+2
    cells = [(2+w, 2+W+i, 0, m[w][i]) for w in rows for i in cols]
    start = cells + [(0, 2+w, *a[w]) for w in rows]
    k = len(start)

    def make_edges(low):
        return start + [(2+W+i, 1, low[i], c[i][1]) for i in cols] + [(1, 0, A, B)]

    def matrix(x):
        return tuple(tuple(x[w*D:(w+1)*D]) for w in rows)

    edges = make_edges([p[0] for p in c])
    base = feasible(n, edges)
    if base is None:
        return bad
    mins = []
    failing = None
    for i in cols:
        witness = minimize(n, edges, base, k+i)
        mins.append(f[i] + witness[k+i])
        if mins[-1] < q[i] and failing is None:
            failing = matrix(witness)

    # Two-stage maximum flow. Mandatory worker capacity is available
    # separately. Optional worker capacity uses one shared extra budget.
    h = [min(c[i][1], max(q[i]-f[i], c[i][0])) for i in cols]
    g = Network(n+1)
    lower = sum(l for l, _ in a)
    g.add(0, n, B-lower)
    for w in rows:
        g.add(0, 2+w, a[w][0])
        g.add(n, 2+w, a[w][1]-a[w][0])
    for u, v, _, cap in cells:
        g.add(u, v, cap)
    index = [g.add(2+W+i, 1, c[i][0]) for i in cols]
    need = sum(l for l, _ in c)
    if g.augment(0, 1, need) != need:
        raise RuntimeError("lower targets not routable")
    for i in cols:
        g.cap[index[i]] += h[i]-c[i][0]
    g.augment(0, 1, sum(h)-need)
    v = [g.cap[j ^ 1] for j in index]
    reached = g.reachable(0)
    cut = tuple(i for i in cols if 2+W+i not in reached)
    best = feasible(n, make_edges(v))
    assert best is not None
    deficit = sum(max(0, q[i]-f[i]-best[k+i]) for i in cols)
    assert deficit == sum(max(0, q[i]-f[i]-c[i][1]) + h[i]-v[i] for i in cols)
    closest = matrix(best)
    return dict(status='fail' if deficit else ('pending' if failing is not None else 'pass'),
                passing=None if deficit else closest, failing=failing, closest=closest,
                deficit=deficit, cut=cut, minimum=tuple(mins))


def check(seed=20261223):
    """Direct integer-box enumeration independent of every flow routine."""
    rng = Random(seed)
    reports = {k: 0 for k in ('pass', 'pending', 'fail', 'inconsistent')}
    points = 0

    def trial(f, q, m, a, c, t):
        nonlocal points
        outcome = decide(f, q, m, a, c, t)
        reports[outcome['status']] += 1
        d = len(f)
        w = len(m)
        I = range(d)
        W = range(w)
        feasible_pairs = {}
        for vec in product(*(range(cap+1) for row in m for cap in row)):
            points += 1
            x = tuple(vec[j*d:j*d+d] for j in W)
            if not t[0] <= sum(vec) <= t[1]:
                continue
            if any(not a[j][0] <= sum(x[j]) <= a[j][1] for j in W):
                continue
            y = tuple(sum(row[i] for row in x) for i in I)
            if any(not c[i][0] <= y[i] <= c[i][1] for i in I):
                continue
            cost = sum(max(0, q[i]-f[i]-y[i]) for i in I)
            feasible_pairs[x] = (cost, y)
        cut_ok = True
        mu = [c[i][0] for i in I]
        for bits in product((0, 1), repeat=d):
            S = tuple(i for i in I if bits[i])
            T = tuple(i for i in I if not bits[i])
            def L(Z):
                return sum(max(0, a[j][0]-sum(m[j][i] for i in I if i not in Z)) for j in W)
            def U(Z):
                return sum(min(a[j][1], sum(m[j][i] for i in Z)) for j in W)
            P = max(L(S), t[0]-U(T))
            R = min(U(S), t[1]-L(T))
            ceiling = sum(c[i][1] for i in S)
            cut_ok &= P <= ceiling and sum(c[i][0] for i in S) <= R
            for i in S:
                mu[i] = max(mu[i], P-ceiling+c[i][1])
        assert cut_ok == bool(feasible_pairs)
        if not feasible_pairs:
            assert outcome['status'] == 'inconsistent'
            assert all(v is None for k, v in outcome.items() if k != 'status')
            return
        costs = [v[0] for v in feasible_pairs.values()]
        best, worst = min(costs), max(costs)
        assert outcome['deficit'] == best == feasible_pairs[outcome['closest']][0]
        assert outcome['status'] == ('fail' if best else ('pending' if worst else 'pass'))
        assert (outcome['passing'] is None) == (best > 0)
        if worst:
            assert feasible_pairs[outcome['failing']][0] > 0
        else:
            assert outcome['failing'] is None
        if not best:
            assert feasible_pairs[outcome['passing']][0] == 0
        assert outcome['minimum'] == tuple(f[i] + min(y[i] for _, y in feasible_pairs.values()) for i in I)
        assert outcome['minimum'] == tuple(f[i]+mu[i] for i in I)
        # Check every subset against the displayed quantitative bound.
        h = [max(c[i][0], min(q[i]-f[i], c[i][1])) for i in I]
        base = sum(max(0, q[i]-f[i]-c[i][1]) for i in I)
        scores = {}
        for bits in product((0, 1), repeat=d):
            S = tuple(i for i in I if bits[i])
            p = [sum(m[j][i] for i in S) for j in W]
            rank = min(sum(min(p[j], a[j][1]) for j in W),
                       t[1]-sum(max(0, a[j][0]-p[j]) for j in W))
            scores[S] = base + sum(h[i] for i in S) - rank
        assert max(scores.values()) == scores[outcome['cut']] == best

    def intervals(n):
        return [(i, j) for i in range(n+1) for j in range(i, n+1)]
    for a, b, c, d, t in product(*([intervals(2)]*4), intervals(4)):
        trial((0, 0), (1, 1), ((1, 1), (1, 1)), (a, b), (c, d), t)
    print('All 2 x 2 unit-capacity intervals at quota (1,1):', sum(reports.values()), reports)
    for _ in range(1200):
        w, d = rng.choice(((2, 3), (3, 2), (1, 4), (3, 3)))
        m = [[rng.randrange(2 if w*d > 6 else 3) for _ in range(d)] for _ in range(w)]
        P = lambda n: rng.choice(intervals(n))
        a = [P(sum(row)) for row in m]
        c = [P(sum(col)) for col in zip(*m)]
        f = [rng.randrange(3) for _ in range(d)]
        q = [rng.randrange(1, 5) for _ in range(d)]
        trial(f, q, m, a, c, P(sum(map(sum, m))))
    print('Including mixed cases:', sum(reports.values()), reports, 'matrices', points)
    assert decide([1, 2], [1, 2], [], [])['status'] == 'pass'
    assert decide([1, 2], [1, 2], [], [], total=(1, 1))['status'] == 'inconsistent'
    assert decide([0], [1], [[2]], None, total=(-1, 4))['status'] == 'pending'
    assert decide([0], [1], [[2]], [(2, 1)])['status'] == 'inconsistent'
    z = decide([0, 0, 1], [1, 1, 1], [(1, 1, 0), (0, 0, 1)], [(1, 1), (1, 1)])
    assert z['cut'] == (0, 1) and z['deficit'] == 1
    print('Five edge and example checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
