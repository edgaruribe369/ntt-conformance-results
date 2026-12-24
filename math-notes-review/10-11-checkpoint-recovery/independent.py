"""Independent checks of the merged checkpoint manuscript, Python 3.11+.

python3 -B independent.py
python3 -B independent.py --capacity 1260 12 133 2 29
python3 -B independent.py --deadline 12060 12 133 2 29

No solver imports.  The bulk check reads the immutable tables in the two
sibling working-paper directories.  Capacity mode needs only this file.
"""
import argparse
import csv
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from math import ceil, floor
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
TEN = BASE / "10-replay-budgets"
ELEVEN = BASE / "11-critical-checkpoints"


def _crossing(row, target, last, cursor):
    """Maximize min(target-u, row[u]) over integer u from 0 to last."""
    while cursor <= last and cursor + row[cursor] < target:
        cursor += 1
    # At an integer crossing row[cursor-1] <= target-cursor as well.
    if cursor > last:
        return row[last], cursor
    return target - cursor, cursor


def capacities(V, c, H, B):
    """Yield (credit cap, arrays by interruption count and net slack).

    Array h=0 is represented by None (no finite upper bound).
    V omits restart charges.  Positive jobs have total slack v + h*r.
    """
    if (not all(type(z) is int for z in (V, c, H, B))
            or c < 1 or min(V, H, B) < 0):
        raise ValueError("need integer V,H,B >= 0 and c >= 1")
    old = [None] + [[s//h for s in range(V+1)] for h in range(1, H+1)]
    yield 0, old
    for b in range(1, B+1):
        new = [None]
        for h in range(1, H+1):
            direct_cursor = save_cursor = 0
            row = []
            for s in range(V+1):
                if h == 1:
                    best = s
                else:
                    best, direct_cursor = _crossing(new[h-1], s, s, direct_cursor)
                x = s-c
                if x >= 1:
                    target = x + old[h][x]
                    via_save = target
                    if h > 1:
                        via_save, save_cursor = _crossing(old[h-1], target, x-1, save_cursor)
                    best = max(best, via_save)
                row.append(best)
            new.append(row)
        old = new
        yield b, old


def capacity(s, c, r, h, b):
    """Greatest useful work with s extra slots. None means unbounded."""
    if (not all(type(z) is int for z in (s, c, r, h, b))
            or c < 1 or min(s, r, h, b) < 0):
        raise ValueError("need integer s,r,h,b >= 0 and c >= 1")
    if h == 0:
        return None
    v = s-h*r
    if v < 0:
        return 0
    for _, rows in capacities(v, c, h, b):
        pass
    return rows[h][v]


def deadline(T, c, r, h, b):
    """Most useful slots admissible at an absolute reservation of T slots."""
    if (not all(type(z) is int for z in (T, c, r, h, b))
            or c < 1 or min(T, r, h, b) < 0):
        raise ValueError("need integer T,r,h,b >= 0 and c >= 1")
    if h == 0:
        return T
    limit = T-h*r
    if limit <= 0:
        return 0
    V = 1
    while True:
        for _, rows in capacities(V,c,h,b):
            pass
        if V+rows[h][V] >= limit:
            answer, u = _crossing(rows[h],limit,V,0)
            assert u <= V and answer == limit-u
            assert rows[h][u] >= answer
            assert u == 0 or rows[h][u-1] < answer+1
            return answer
        V = min(2*V,limit)


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def check_enclosures():
    jobs = defaultdict(list)
    data = read(ELEVEN/"enclosures.csv")
    for row in data:
        L, h, b = (int(row[k]) for k in ("L", "h", "b"))
        assert R(row["alpha"])*L == b
        for key, offset in (("V", 0), ("V_minus_one", -1), ("V_plus_h", h)):
            jobs[b+offset].append((L**2, h, int(row[key])))
        A = R(2*h) + R(h*(h+1), 8) - sum(R(1, 2*j+2) for j in range(1,h+1))
        lo = (int(row["V_plus_h"])-A)/L
        hi = R(int(row["V_minus_one"])+h+1, L)
        assert lo <= hi
        assert floor(10**6*lo) == int(row["lower_millionths"])
        assert ceil(10**6*hi) == int(row["upper_millionths"])
    V = max(v for group in jobs.values() for n, h, v in group)
    count = 0
    for b, rows in capacities(V, 1, 4, max(jobs)):
        for n, h, v in jobs.get(b, []):
            assert v >= 1 and rows[h][v-1] < n <= rows[h][v], (b, n, h, v)
            count += 1
    assert count == 1392 and len(data) == 464
    print(f"{count} integer minima checked at both sides, {len(data)} rational intervals")


def check_cases():
    # Group by write time, first certifying both binary deadline decisions.
    cases = defaultdict(lambda: defaultdict(list))
    for row in read(ELEVEN/"scenarios.csv"):
        cases[int(row["c"])][int(row["b"])].append(row)
    tests = 0
    for c, rows_for_c in cases.items():
        for b, rows in capacities(1380, c, 3, max(rows_for_c)):
            for row in rows_for_c[b]:
                n, r, h = (int(row[k]) for k in ("n","r","h"))
                for s in (1260, 1380):
                    admissible = s >= h*r and n <= rows[h][s-h*r]
                    assert admissible == bool(int(row[f"feasible_{s}"]))
                    tests += 1
    assert tests == 7272
    print(f"{tests} modeled admission decisions at two deadlines")
    assert capacity(0,1,0,0,0) is None
    assert capacity(3,1,2,2,1) == 0
    assert capacity(21,2,3,2,0) == 7
    caps = (28,29,30,60)
    assert deadline(10,1,1,0,0) == 10
    assert deadline(10,1,3,2,0) == 1
    assert deadline(3,1,2,2,1) == 0
    print("Modeled useful slots at caps 28, 29, 30 and 60 for 405B, c=12, r=133, h=2")
    for s, expected in ((1257,[10532,10791,11041,14946]),
                        (1258,[10542,10801,11052,14978]),
                        (1260,[10570,10830,11082,15036])):
        amounts = [capacity(s,12,133,2,b) for b in caps]
        assert amounts == expected
        print("slack",s,amounts)
    amounts = [deadline(12060,12,133,2,b) for b in caps]
    assert amounts == [10784,10801,10817,10948]
    print("wall time",12060,amounts)


def guarded_words(H=2, B=8, S=60, N=90, c=2, r=3, Q=96):
    """Integer counts of winning words over Q symbols under p=1/Q.

    One symbol denotes failure.  Protected slots can have arbitrary symbols.
    Optimize while working backwards across volatile progress a. No reserve
    formula, segment choice, candidate reduction or prefix sums are used.
    None means an obligatory branch misses its deadline. Zero is a valid
    probability after the protection requirement has been discharged.
    """
    powers = [Q**k for k in range(N+S+1)]
    q = Q-1
    for h in range(H+1):
        fresh = []
        for b in range(B+1):
            fresh.append([])
            for s in range(S+1):
                row = [powers[s]]
                fresh[b].append(row)
                def lost(tokens, slack, work):
                    if slack < 0:
                        return None if h else 0
                    z = (previous if h else fresh)[tokens][slack][work]
                    return None if z is None else powers[r]*z

                for n in range(1,N+1):
                    win = powers[s]  # terminal success has s unused slots
                    for a in range(n-1,-1,-1):
                        failure = lost(b,s-a-1-r,n)
                        # A negative failure allowance is forbidden when
                        # protection remains, a losing word otherwise.
                        if win is None or failure is None:
                            win = None
                        else:
                            win = q*win + failure
                        if a == 0 or b == 0 or s < c:
                            continue
                        write = fresh[b-1][s-c][n-a]
                        if write is None:
                            continue
                        # Work backwards across all exposed write slots.
                        for j in range(c,0,-1):
                            failure = lost(b-1,s-a-j-r,n)
                            if failure is None:
                                write = None
                                break
                            write = q*write + failure
                        if write is not None and (win is None or write > win):
                            win = write
                    row.append(win)
        yield h, fresh
        previous = fresh


def check_stochastic():
    table = {(0,int(row["cap"]),int(row["slack"])):row
             for row in read(TEN/"frontier.csv")}
    table.update({(int(row["failures"]),int(row["cap"]),int(row["slack"])):row
                  for row in read(TEN/"guarded.csv")})
    count = 0
    for h, rows in guarded_words():
        for b, row in enumerate(rows):
            for s, states in enumerate(row):
                val = states[-1]
                match = table.get((h,b,s))
                assert (val is None) == (match is None), (h,b,s)
                if match is not None:
                    assert int(match["denominator"]) == 96**(90+s)
                    assert val == int(match["guarded_num" if h else "adaptive_num"]), (h,b,s)
                    count += 1
    assert count == len(table) == 864
    print(f"{count} exact adaptive and guarded probability numerators, "
          f"{3*9*61-count} infeasible guarded states")


def characteristic(steps):
    """Two-fault normalized ODE by quadrature, bypassing the implicit root.

    d=1, u=t+1, a=K/u^2, da/d(log u)=1-sqrt(2*a)-2*a.
    Set a=a_star-(a_star-a_initial)*exp(-x) to cancel the endpoint zero.
    """
    P = (D(3)+D(5).sqrt()).sqrt()
    star = 1/P**2
    initial = D(9)/50  # K(3/2,1)=9/8, u=5/2
    root = star.sqrt()
    Q = D(2).sqrt()
    dx = D(48)/steps
    factor = (-dx).exp()
    z = star-initial
    u = D(5)/2
    out = []
    for half in range(2):
        total = D(0)
        for i in range(steps+1):
            a = star-z
            value = 1/(2+Q/(root+a.sqrt()))
            total += value * (1 if i in (0,steps) else 2 if i%2 == 0 else 4)
            if i < steps:
                z *= factor
        u *= (total*dx/3).exp()
        S = 1/a.sqrt()
        out.append((P-S*(1-1/u),S-P))
    (d1,g1),(d2,g2) = out
    slope = (g1/g2).ln()/(d1/d2).ln()
    return slope, g2/(d2**((5+D(5).sqrt())/2)), d2, g2


def check_exponent():
    with localcontext() as ctx:
        ctx.prec = 80
        rough = characteristic(4096)
        fine = characteristic(8192)
        slope, amplitude, distance, gap = fine
        assert abs(slope-(5+D(5).sqrt())/2) < D("1e-12")
        assert abs(amplitude-D("0.09004")) < D("5e-6")
        assert max(abs(a/b-1) for a,b in zip(rough,fine)) < D("1e-11")
        print(f"ODE secant exponent {slope:.14f}, scaled gap {amplitude:.14f}, "
              f"final distance {distance:.6E}, gap {gap:.6E}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--capacity",nargs=5,metavar=("SLACK","WRITE","RESTORE","FAULTS","CAP"),type=int)
    group.add_argument("--deadline",nargs=5,metavar=("WALL","WRITE","RESTORE","FAULTS","CAP"),type=int)
    args = parser.parse_args()
    if args.capacity is not None:
        answer = capacity(*args.capacity)
        print("unbounded" if answer is None else answer)
    elif args.deadline is not None:
        print(deadline(*args.deadline))
    else:
        if not __debug__:
            raise RuntimeError("checks require assertions")
        check_enclosures()
        check_cases()
        check_stochastic()
        check_exponent()
