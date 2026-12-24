"""Independent checks for modular transfer and short reporting windows.

Run python3 -B check_transfer.py. Keep the five run CSVs and the sibling
Paper 15 observations.csv. Only the Python standard library is used.
The direct tests use signed boxes of actual arrival times, then small
nonnegative histograms with exact deletion margins. Counts are integer
cumulative totals, never floating point probabilities.
"""
from collections import Counter, defaultdict
from csv import DictReader
from pathlib import Path
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd


def determinant(a):
    """Small exact determinants by cofactor expansion, including det(empty)=1."""
    if not a:
        return 1
    return sum((-1)**j * x * determinant([row[:j] + row[j+1:] for row in a[1:]])
               for j, x in enumerate(a[0]) if x)


def last_factor(omitted):
    """Largest Smith factor from consecutive determinantal divisors."""
    k = len(omitted)
    if not k:
        return 1
    a = [[comb(t, j) for t in omitted] for j in range(k)]
    g = 0
    for i, j in product(range(k), repeat=2):
        minor = [row[:j] + row[j+1:] for row in a[:i] + a[i+1:]]
        g = gcd(g, determinant(minor))
    d = abs(determinant(a))
    assert g and d and d % g == 0
    return d // g


def transfers(omitted, m, reference, target):
    """Prediction for full target residues from the retained reference times."""
    return target % gcd(m, reference * last_factor(omitted)) == 0


# Common input partition. First block has four arrivals, the next k blocks
# have one binary arrival each. The four rules below include a zero signed
# coefficient even though every input affects that rule somewhere.
RULES = {
    1: lambda a,b,c,d: max(a,b,c,d),
    -2: lambda a,b,c,d: max(a,sorted((b,c,d))[1]),
    3: lambda a,b,c,d: sorted((a,b,c,d))[1],
    0: lambda a,b,c,d: min(max(a,b),max(b,c),max(c,d)),
}


def contrast(k, offset, rule, length):
    """Evaluate every corner directly, with no polynomial or moment formula.

    First-block arrivals range from offset to offset+1. Trailing singleton
    arrivals are 0 or 1. The signs split corners into two nonnegative
    one-copy histograms with identical exact deletion margins.
    """
    counts = [0] * (length+1)
    margins = Counter()
    for bits in product(range(2), repeat=k+4):
        x = tuple(v+offset for v in bits[:4]) + bits[4:]
        sign = (-1)**sum(bits)
        for i in range(len(x)):
            margins[i, x[:i]+x[i+1:]] += sign
        counts[rule(*x[:4]) + sum(x[4:])] += sign
    assert not any(margins.values()) and sum(counts) == 0
    return tuple(sum(counts[:t+1]) for t in range(length))


def direct_profiles(k, r, m):
    """Enumerate every hidden-coordinate residue tuple using actual rules."""
    length = k+r
    columns = {a: [contrast(k, i, rule, length) for i in range(r)]
               for a, rule in RULES.items()}
    # The actual first block has equal ceilings r. For its sum with the
    # k binary durations each shifted corner box supplies one profile column.
    for h in product(range(m), repeat=r):
        out = {}
        for a, col in columns.items():
            out[a] = tuple(sum(v*x for v,x in zip(h,row)) % m for row in zip(*col))
        assert not any(out[0])
        for a, row in out.items():
            assert row == tuple(a*x % m for x in out[1])
        yield out


def cross_checks():
    """Compare Smith predictions with explicit observational ambiguity."""
    settings = denied = tuples = 0
    for k, r in product(range(5), range(1,5)):
        if k+r > 7:
            continue
        for m in range(2, 10):
            profiles = list(direct_profiles(k, r, m))
            tuples += len(profiles)
            for omitted in combinations(range(k+r), k):
                retained = tuple(t for t in range(k+r) if t not in omitted)
                bad = set()
                # A discrepancy is a difference of two histograms. It is
                # hidden precisely when its retained reference residues vanish.
                for out in profiles:
                    visible = [a for a in RULES if any(out[a])]
                    for a in RULES:
                        if not any(out[a][t] for t in retained):
                            bad.update((a,b) for b in visible)
                for a,b in product(RULES, repeat=2):
                    result = transfers(omitted, m, a, b)
                    assert result == ((a,b) not in bad), (k,r,m,omitted,a,b)
                    settings += 1
                    denied += not result
    print("Direct profile tuples", tuples, "transfer decisions", settings,
          "permitted", settings-denied, "denied", denied)


def check_examples():
    """Zero, nonunit and complementary-minor cases."""
    assert last_factor((3,17,32)) == 3045
    assert last_factor((0,3,6)) == 9  # determinant 27, penultimate divisor 3
    assert transfers((0,3,6), 27, 1, 9)
    assert not transfers((0,3,6), 27, 1, 3)
    assert transfers((0,2), 6, -2, -2)
    assert not transfers((0,2), 6, -2, 1)
    assert not transfers((0,2), 4, -2, -2)
    assert transfers((0,2), 4, 0, 0)
    assert not transfers((0,2), 4, 0, 1)
    assert transfers((), 9, 0, 0)
    # A real collision. At modulus 4, the signed -2 rule has end counts
    # -2 and -2, yet the sole retained middle tick has discrepancy 4.
    assert contrast(2, 0, RULES[-2], 3) == (-2,4,-2)


def report(entries, length):
    """Return complete deletion margins and all active cumulative counts."""
    d = len(entries[0])
    margins = tuple(tuple(sorted(x[:i]+x[i+1:] for x in entries)) for i in range(d))
    cdf = tuple(sum(sum(x) <= t for x in entries) for t in range(length))
    return margins, cdf


def finite_checks():
    """Enumerate raw multisets, including all pairs within every margin class."""
    samples = pairs = early = late = collisions = 0
    for ceilings in ((1,1), (2,2), (1,1,1), (1,1,2)):
        length, n = sum(ceilings), min(ceilings)
        cells = list(product(*(range(x+1) for x in ceilings)))
        choices = list(combinations(range(length), len(ceilings)-1))
        for N in range(1, 9 if len(cells) <= 9 else 7):
            groups = defaultdict(list)
            for entries in combinations_with_replacement(cells, N):
                margins, cdf = report(entries, length)
                groups[margins].append(cdf)
                samples += 1
            for group in groups.values():
                for left, right in combinations(group, 2):
                    pairs += 1
                    gap = tuple(abs(x-y) for x,y in zip(left,right))
                    assert max(gap)*(n+1) <= N*n
                    for m in range(2,6):
                        for omitted in choices:
                            small = N*n < m*(n+1)
                            early += small
                            late += not small
                            match = not any(v % m for t,v in enumerate(gap)
                                            if t not in omitted)
                            if match and small:
                                assert not any(gap)
                            if match and any(v % m for v in gap):
                                collisions += 1
                                assert not transfers(omitted, m, 1, 1)
    assert collisions
    print("Raw histograms", samples, "equal-margin pairs", pairs,
          "below bound", early, "at or above", late,
          "omitted residue collisions", collisions)


def parity_boundary():
    """Two equal-margin samples at N=2m, the sharp binary-coordinate boundary."""
    classes = [[x for x in product(range(2), repeat=3) if sum(x)%2 == s]
               for s in (0,1)]
    (a,left), (b,right) = (report(z,3) for z in classes)
    assert a == b
    # Scale multisets using weights, without materializing repeated rows.
    for m in (2,4,6,8,10,256,65536):
        scale = m//2
        assert all(len(z)*scale == 2*m for z in classes)
        delta = tuple(scale*(x-y) for x,y in zip(left,right))
        assert delta == (scale,-m,scale)
        assert delta[1]%m == 0 and delta[0]%m and delta[2]%m
    print("Seven parity boundary tests passed")



def refine(hist):
    """Bound nonnegative cells using only four exact triple histograms.

    Joining the first two supports gives a superset of every possible cell.
    Intersect with the remaining supports. On each projection row of size c,
    a cell equals c minus the sum over the other cells, so their lower and
    upper estimates bound this cell from above and below, respectively.
    """
    def key(x, i):
        return x[:i]+x[i+1:]
    rows = [defaultdict(list) for _ in hist]
    by_tail = defaultdict(list)
    for a,c,d in hist[1]:
        by_tail[c,d].append(a)
    upper = {}
    for b,c,d in hist[0]:
        for a in by_tail[c,d]:
            x = (a,b,c,d)
            cap = min(tab[key(x,i)] for i, tab in enumerate(hist))
            if cap:
                upper[x] = cap
                for i, table in enumerate(rows):
                    table[key(x,i)].append(x)
    lower = dict.fromkeys(upper,0)
    sweeps = 0
    while True:
        changed = False
        for i, table in enumerate(rows):
            assert table.keys() == hist[i].keys()
            for row, cells in table.items():
                c = hist[i][row]
                minsum = sum(lower[x] for x in cells)
                maxsum = sum(upper[x] for x in cells)
                assert minsum <= c <= maxsum
                for x in cells:
                    a,b = lower[x],upper[x]
                    lo = max(a,c - maxsum + b)
                    hi = min(b,c - minsum + a)
                    assert lo <= hi
                    if (lo,hi) != (a,b):
                        lower[x],upper[x] = lo,hi
                        changed = True
        if not changed:
            return lower,upper,sweeps
        sweeps += 1


def observed_reports():
    """Check what triple histograms imply on the six archived traces at 25 us.

    Only evaluation passes enter the histograms. These are finite certificates
    for cell counts. They do not recover the ordering or identity of events.
    A remaining interval would not prove the existence of another histogram.
    """
    root = Path(__file__).resolve().parent
    inputs = [root.parent/'15-joint-telemetry'/'observations.csv']
    inputs += [root/f'run{i}.csv' for i in range(1,6)]
    columns = ('lookup_ns','unwrap_ns','read_ns','open_ns')
    print("Trace, positive cells, candidate cells, unresolved cells, tightening sweeps")
    expected = [(172,173),(154,154),(148,148),(144,144),(152,152),(125,125)]
    for path, sizes in zip(inputs, expected, strict=True):
        with path.open(newline='') as source:
            counts = Counter(tuple(int(row[f])//25000 for f in columns)
                             for row in DictReader(source) if int(row['pass']) >= 4)
        assert sum(counts.values()) == 1920
        hist = [Counter() for _ in range(4)]
        for x,c in counts.items():
            for i, tab in enumerate(hist):
                tab[x[:i]+x[i+1:]] += c
        low,high,sweeps = refine(hist)
        assert set(counts) <= set(high)
        assert all(low[x] <= counts[x] <= high[x] for x in high)
        unresolved = sum(low[x] != high[x] for x in high)
        print(path.name, len(counts), len(high), unresolved, sweeps)
        assert (len(counts),len(high)) == sizes
        assert unresolved == 0 and sweeps == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    check_examples()
    cross_checks()
    finite_checks()
    parity_boundary()
    observed_reports()
