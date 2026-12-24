"""Fixed + movable protection under one loss. Standalone exact tests for Section 9."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import inf
from reserve import EXAMPLE


def purchase(a, width, rate, preview, price):
    """Return price, pool size, fixed quantities. Smallest optimum on ties."""
    if not a or width < 1 or rate < 0 or preview < 0 or price < 1 or min(a) < 0:
        raise ValueError("outside the one-loss model")
    if any(type(x) is not int for x in (*a, width, rate, preview)):
        raise ValueError("counts must be integers")
    ranked = sorted(a, reverse=True) + [0]
    cap = min(width, preview + 1) * rate
    pool = min(cap, ranked[min(len(a), int(price))])
    fixed = tuple(max(z - pool, 0) for z in a)
    return sum(fixed) + price * pool, pool, fixed


@lru_cache(None)
def blind_game(residual, width, rate, preview):
    """Minimize worst calls by explicit decisions, without using an excess bound.

    Each date has two ordinary positions. Each window initially needs
    2*(width-1)+a_i. Subtract fixed final-date service in advance since
    eligibility spans the window and a_i<=2. State is the outstanding
    work in the current window. Loss date 0 represents a clear calendar.
    """
    n = len(residual) * width
    def initial(i):
        return 2 * (width - 1) + residual[i]

    @lru_cache(None)
    def play(t, work, paths):
        if t > n:
            return 0
        groups = {}
        for loss in paths:
            observed = loss if loss <= t + preview else 0
            groups.setdefault(observed, []).append(loss)
        value = 0
        for known, possible in groups.items():
            left = max(0, work - 2 * (known != t))
            best = inf
            for use in range(min(left, rate) + 1):
                rem = left - use
                if t % width == 0:
                    if rem:
                        continue
                    if t < n:
                        rem = initial(t // width)
                best = min(best, use + play(t + 1, rem, tuple(possible)))
            value = max(value, best)
        return value
    return play(1, initial(0), tuple(range(n + 1)))


def exhaustive():
    settings = menus = 0
    prices = [Q(1), Q(3, 2), Q(2), Q(5, 2), Q(3), Q(4)]
    for m in range(1, 4):
        for a in product(range(3), repeat=m):
            for width, rate, w in product((1, 2, 3), range(3), range(4)):
                options = []
                for residual in product(*(range(x + 1) for x in a)):
                    b = blind_game(residual, width, rate, w)
                    menus += 1
                    if b < inf:
                        options.append((sum(a) - sum(residual), b))
                for c in prices:
                    expected = min((f + c*b, b) for f,b in options)
                    assert expected == purchase(a, width, rate, w, c)[:2], (a,width,rate,w,c)
                    settings += 1
    print(settings, "price comparisons,", menus, "fixed menu evaluations")


def inventory():
    count = 0
    a = (128, 160, 224, 96)
    for rate, w in product(range(225), range(2)):
        cost, pool, fixed = purchase(a, 2, rate, w, Q(5, 2))
        q = min(128, rate * (1 + w))
        assert pool == q
        assert cost == (608-Q(3,2)*q if q<=96 else 512-Q(1,2)*q)
        for lost in range(9):
            remaining = [n for _, _, n in EXAMPLE]
            total = 0
            for t in range(1, 9):
                i = (t - 1) // 2
                seen = lost if lost <= t + w else 0
                extra = 0
                if seen in (2*i+1, 2*i+2):
                    target = a[i] - fixed[i]
                    extra = max(0, target-rate) if t % 2 else min(target,rate)
                assert 0 <= extra <= rate
                total += extra
                free = 256 * (t != lost) + extra + (fixed[i] if not t % 2 else 0)
                for j in sorted(range(len(EXAMPLE)), key=lambda k: EXAMPLE[k][1]):
                    start, end, _ = EXAMPLE[j]
                    if start <= t <= end:
                        take = min(free,remaining[j])
                        free -= take
                        remaining[j] -= take
                    if end <= t:
                        assert remaining[j] == 0
            assert total <= pool and sum(remaining)==0
            count += 1
    print(count, "earliest-deadline inventory replays")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exhaustive()
    inventory()
