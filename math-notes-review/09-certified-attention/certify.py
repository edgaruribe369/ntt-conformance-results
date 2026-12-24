"""Integer certificates for attention with one-hot values and squared distances.

Distances are integers. A block discloses class counts, a distance box and,
optionally, the sum of distances. This file needs Python 3.11+ only.
"""


def _unit_step(tau, unit):
    """Enclose exp(-1/tau) by rational alternating series."""
    den = num = 1
    for j in range(1, 10000):
        last_num, last_den = num, den
        num = tau*j*num + (-1 if j % 2 else 1)
        den *= tau*j
        if den > unit:
            if j % 2:
                return unit*num//den, -(-unit*last_num//last_den)
            return unit*last_num//last_den, -(-unit*num//den)
    raise ArithmeticError("precision outside supported range")


class Weights:
    """Reusable outward intervals, with one common scale for all distances."""
    def __init__(self, tau, dmax=16384, bits=512):
        if not all(type(v) is int for v in (tau, dmax, bits)):
            raise TypeError("integer temperature, distance ceiling and precision required")
        if tau < 1 or dmax < 0 or not 8 <= bits <= 4096:
            raise ValueError("out of range")
        self.unit = unit = 1 << bits
        self.tau, self.bits = tau, bits
        a, b = _unit_step(tau, unit)
        lo, hi = [unit], [unit]
        for _ in range(dmax):
            lo.append((lo[-1]*a) >> bits)
            hi.append(-((-hi[-1]*b) >> bits))
        self.lo, self.hi = lo, hi


def _check(w, counts, lo, hi, total):
    if not counts or any(type(c) is not int or c < 0 for c in counts) or not sum(counts):
        raise ValueError("nonempty page of nonnegative integer counts required")
    if not all(type(v) is int for v in (lo, hi)) or not 0 <= lo <= hi < len(w.lo):
        raise ValueError("invalid distance enclosure")
    if total is not None and (type(total) is not int or not lo*sum(counts) <= total <= hi*sum(counts)):
        raise ValueError("inconsistent distance sum")


def bounds(w, counts, lo, hi, total=None):
    """Return lower and upper class masses in w.unit units, rounded outward."""
    _check(w, counts, lo, hi, total)
    if total is None or lo == hi:
        return [c*w.lo[hi] for c in counts], [c*w.hi[lo] for c in counts]
    n, span = sum(counts), hi-lo
    residual = total - n*lo
    lower, upper = [], []
    cache = {0: (0, 0)}
    for c in counts:
        if c not in cache:
            # Largest possible total in this class, distributed evenly.
            a, b = divmod(min(c*span, residual), c)
            low = (c-b)*w.lo[lo+a] + (b*w.lo[lo+a+1] if b else 0)
            # Smallest possible total, allocated to as few entries as possible.
            j, r = divmod(max(0, residual-(n-c)*span), span)
            high = j*w.hi[hi]+(c-j-int(bool(r)))*w.hi[lo]
            if r:
                high += w.hi[lo+r]
            cache[c] = (low, high)
        left, right = cache[c]
        lower.append(left)
        upper.append(right)
    return lower, upper


def winner(lower, upper):
    """Return a strict winner, or None if more pages or precision are required."""
    if not lower or len(lower) != len(upper) or any(l > u for l, u in zip(lower, upper)):
        raise ValueError("invalid intervals")
    k = max(range(len(lower)), key=lower.__getitem__)
    return k if all(lower[k] > x for j, x in enumerate(upper) if j != k) else None
