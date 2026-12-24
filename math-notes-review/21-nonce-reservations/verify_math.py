"""Independent sequential game oracle and exhaustive tests, standard library."""
from functools import cache
from itertools import combinations_with_replacement as cwr
from planner import design, least_writes

INF = float('inf')


@cache
def oracle(n, caps, f):
    """Allocator learns every exit type and progress after every move."""
    if n <= 0:
        return 0
    if not caps:
        return INF
    best = INF
    for j, cap in enumerate(caps):
        if j and caps[j - 1] == cap:
            continue
        left = caps[:j] + caps[j+1:]
        for size in range(cap + 1):
            worst = oracle(n - size, left, f)
            for i, m in enumerate(f):
                if i and f[i-1] == m:
                    continue
                rem = f[:i] + f[i+1:]
                for done in range(m, size):
                    worst = max(worst, oracle(n - done, left, rem))
            best = min(best, size + worst)
    return best


@cache
def fixed(grants, f):
    """All exit placements on this vector, without sorting its entries."""
    if not grants:
        return 0
    b, tail = grants[0], grants[1:]
    val = b + fixed(tail, f)
    for i, m in enumerate(f):
        if m < b:
            val = min(val, m + fixed(tail, f[:i] + f[i+1:]))
    return val


def check(n, caps, fam):
    a = design(n, caps, fam)
    truth = [oracle(n, tuple(sorted(caps)), tuple(sorted(f))) for f in fam]
    assert a.get('reserve', INF) == max(truth), (n, caps, fam, a, truth)
    if max(truth) != INF:
        b = tuple(a['grants'])
        assert all(0 <= x <= v for x, v in zip(b, caps))
        assert sum(b) == max(truth)
        assert a['costs'] == truth
        assert a['guarantees'] == [fixed(b, tuple(f)) for f in fam]


def run():
    if not __debug__:
        raise RuntimeError('enable assertions')
    singles = families = inverse = feasible = 0
    for w in range(1, 5):
        for caps in cwr(range(5), w):
            for k in range(w+2):
                for f in cwr(range(4), k):
                    for n in range(1, 10):
                        check(n, caps, [f])
                        singles += 1
                        feasible += int(oracle(n, caps, f) != INF)
            for f, g in [((0,), (1,1)), ((0,0), (0,1,2)), ((0,3), (1,1,1))]:
                for n in range(1, 10):
                    check(n, caps, [f, g])
                    families += 1
    print('single profiles, feasible, families:', singles, feasible, families)
    print('cached game states:', oracle.cache_info().currsize)
    for n in range(1, 21):
        for k in range(6):
            for f in cwr(range(5), k):
                possible = [design(n, [n]*w, [f]).get('reserve', INF)
                            for w in range(1, n+k+1)]
                for r in range(n, 2*n+1):
                    truth = next((i for i, t in enumerate(possible, 1) if t <= r), None)
                    assert least_writes(n, r, f) == truth, (n, r, f)
                    inverse += 1
    print('inverse cases:', inverse)


if __name__ == '__main__':
    run()

