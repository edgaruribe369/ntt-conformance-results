"""Offline exact checks, independent of the original scheduling oracle."""
from itertools import combinations, combinations_with_replacement, product, accumulate
from unittest import TestCase, main
from retirement import schedule, worst
from reserves import EXAMPLE, reserve, rescue


def worlds(c, f):
    service = [i for i,x in enumerate(c, 1) if x]
    for k in range(min(len(service),f)+1):
        for loss in combinations(service, k):
            yield loss, tuple(0 if t in loss else x for t,x in enumerate(c,1))


def least_prefix(c, L, N, f, w):
    """Finite scenario system using all lower/upper difference constraints."""
    paths, edges, nodes = {}, set(), {None}
    for loss, service in worlds(c, f):
        path = [None]
        for t, room in enumerate(service, 1):
            u = (t, tuple(d for d in loss if d <= t+w))
            nodes.add(u)
            edges.add((path[-1],u,0))
            edges.add((u,path[-1],-min(room,N)))
            path.append(u)
            if t >= L:
                edges.add((path[t-L],u,N))
        paths[loss] = path
    x = {v:0 for v in nodes}
    for _ in nodes:
        old = x.copy()
        for u,v,h in edges:
            x[v] = max(x[v],old[u]+h)
        if x == old:
            return {loss:tuple(x[v] for v in path[1:]) for loss,path in paths.items()}
    return None


def assignment_loads(jobs, n):
    """Every assignment of each individual job to one date inside its window."""
    for dates in product(*(range(r,d+1) for r,d in jobs)):
        yield tuple(dates.count(t) for t in range(1,n+1))


def det(a):
    if not a:
        return 1
    return sum((-1)**j*v*det([r[:j]+r[j+1:] for r in a[1:]])
               for j,v in enumerate(a[0]) if v)


def intervals(n):
    return list(combinations_with_replacement(range(1,n+1), 2))


class Checks(TestCase):
    def test_recurring_difference_constraints(self):
        tests = prefixes = passed = 0
        for c in product((0,1,2), repeat=5):
            for L,N,f in [(2,1,1),(3,2,1),(4,2,2),(4,3,1),(5,2,0)]:
                for w in range(L):
                    tests += 1
                    ref = least_prefix(c,L,N,f,w)
                    if ref is None:
                        with self.assertRaises(ValueError):
                            worst(c,L,N,f,w)
                        continue
                    passed += 1
                    for loss,expected in ref.items():
                        actual = schedule(c,L,N,f,w,loss)
                        self.assertEqual(tuple(accumulate(actual.moves)),expected)
                        prefixes += len(expected)
                    self.assertEqual(worst(c,L,N,f,w)[0],max(v[-1] for v in ref.values()))
        print("Recurring systems, feasible, compared prefixes", tests, passed, prefixes)

    def test_mixed_individual_assignments(self):
        n = 3
        tests = histories = 0
        for m in range(4):
            proposals = [v for v in product(range(m+1),repeat=n) if sum(v)<=m]
            for jobs in combinations_with_replacement(intervals(n),m):
                inputs = [(r,d,1) for r,d in jobs]
                loads = set(assignment_loads(jobs,n))
                for c in product(range(3),repeat=n):
                    # A candidate fixed vector must dominate at least one
                    # load residual in *each* history, not globally one load.
                    costs = {}
                    for loss,s in worlds(c,n):
                        deficits = {tuple(max(0,x-y) for x,y in zip(v,s)) for v in loads}
                        costs[loss] = deficits
                        best = min(map(sum,deficits))
                        self.assertEqual(sum(rescue(s, inputs)),best)
                    for f in range(n+1):
                        tests += 1
                        p = reserve(c,inputs,f)
                        applicable = [v for loss,v in costs.items() if len(loss)<=f]
                        histories += len(applicable)
                        def works(extra):
                            return all(any(all(x<=y for x,y in zip(z,extra))
                                           for z in v) for v in applicable)
                        self.assertTrue(works(p.fixed))
                        self.assertFalse(any(works(z) for z in proposals if sum(z)<sum(p.fixed)))
                        self.assertEqual(p.elastic,max(min(map(sum,v)) for v in applicable))
                        self.assertEqual(sum(p.fixed),sum(w[2] for w in p.fixed_cuts))
                        self.assertEqual(p.elastic,sum(w[2] for w in p.elastic_cuts))
                        self.assertLessEqual(len(p.losses),f)
                        self.assertEqual(p.elastic,min(map(sum,costs[p.losses])))
        print("Mixed systems, history comparisons",tests,histories)
        self.assertEqual(tests,9072)

    def test_restricted_activation(self):
        # Direct causal necessity on every observed class. A missed backup
        # decision cannot be repaired after the sole ordinary slot is lost.
        for m,d in product(range(1,7),range(1,5)):
            ordinary = tuple(t*(d+1) for t in range(1,m+1))
            for f in range(1,m+1):
                paths = [x for k in range(f+1) for x in combinations(ordinary,k)]
                for w in range(d+2):
                    costs = [0]*len(paths)
                    for t in ordinary:
                        obs = [tuple(u for u in path if u<=t-d+w) for path in paths]
                        forced = {a for a,p in zip(obs,paths) if t in p}
                        for k,a in enumerate(obs):
                            costs[k] += a in forced
                    self.assertEqual(max(costs),m if w<d else f)

    def test_geometry(self):
        n = 5
        a = [[int(r<=t<=d) for t in range(1,n+1)] for r,d in intervals(n)]
        count = 0
        for k in range(1,n+1):
            for rows in combinations(a,k):
                for cols in combinations(range(n),k):
                    self.assertLessEqual(abs(det([[r[i] for i in cols] for r in rows])),1)
                    count += 1
        print("All nonempty interval-matrix minors",count)
        self.assertEqual(abs(det([[0,1,1],[1,0,1],[1,1,0]])),2)

    def test_separation_and_example(self):
        for m,f in product(range(1,7),range(1,5)):
            p = reserve([1]*(m*f),[(i*f+1,i*f+f,1) for i in range(m)],f)
            self.assertEqual((sum(p.fixed),p.elastic),(m,1))
        for f, expected in enumerate([(0,0),(608,224),(1632,480),(1632,640),(1632,896)]):
            c = [256]*8
            p = reserve(c,EXAMPLE,f)
            self.assertEqual((sum(p.fixed),p.elastic),expected)
            for loss,s in worlds(c,f):
                self.assertLessEqual(sum(rescue(s,EXAMPLE)),p.elastic)
                self.assertEqual(sum(rescue([x+y for x,y in zip(s,p.fixed)],EXAMPLE)),0)
            s = [0 if t in p.losses else 256 for t in range(1,9)]
            self.assertEqual(sum(rescue(s,EXAMPLE)),p.elastic)


if __name__ == "__main__":
    main()
