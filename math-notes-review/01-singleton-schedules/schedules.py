"""Independent Bernoulli singleton schedules. All logarithms are natural."""
from fractions import Fraction
from math import ceil, e, exp, expm1, factorial, fsum, inf, log, log1p


def area_bounds(terms=40):
    """Rational enclosure. Each successive term is < half the preceding term."""
    if terms < 1:
        raise ValueError("terms must be positive")
    a = sum(Fraction(factorial(r-1), r**(r+1)) for r in range(1, terms+1))
    return a, a + Fraction(factorial(terms-1), terms**(terms+1))


def gain(k, t):
    """Minus log of the miss probability at rate p = 1 - exp(-t)."""
    if k < 1 or t < 0:
        raise ValueError("require k>=1 and t>=0")
    if k == 1:
        return t
    return -log1p(-k * (-expm1(-t)) * exp(-(k-1)*t))


def grid(n, exponent, lo=0., hi=1., margin=3.):
    """Sufficient grid on n**lo <= k <= n**hi. Return t, not p."""
    if n <= 1 or exponent <= 0 or not 0 <= lo < hi <= 1 or margin <= 0:
        raise ValueError("invalid grid inputs")
    area = float(area_bounds()[0])
    variation = -2 * log1p(-1/e)
    tail = (exp(-margin) + exp(-exp(margin))) / (1-1/e)
    if tail >= area:
        raise ValueError("increase margin")
    start = -hi*log(n)-margin
    width = (hi-lo)*log(n)+2*margin
    size = ceil(width*(exponent+variation)/(area-tail))
    return [exp(start+width*j/size) for j in range(size)]


def profile_grid(n, exponent, bins, margin=3.):
    """Upper sums for the specific profile w(u)=1+u."""
    if bins <= 0:
        raise ValueError("bins must be positive")
    return [t for j in range(bins)
            for t in grid(n, exponent*(1+(j+1)/bins), j/bins, (j+1)/bins, margin)]


def minimum(n, rates, w=lambda u: 1.):
    return min((fsum(gain(k, t) for t in rates)/w(log(k)/log(n)), k)
               for k in range(1, n+1))


if __name__ == "__main__":
    a, b = area_bounds()
    print("A and 1/A (approx)", float(a), 1/float(a))
    for n, L, bins in [(256, 4, 0), (4096, 8, 0), (4096, 8, 2), (4096, 8, 4)]:
        ts = profile_grid(n, L, bins) if bins else grid(n, L)
        score, k = minimum(n, ts, (lambda u: 1+u) if bins else (lambda u: 1))
        print(n, L, bins, len(ts), k, f"{score:.6f}")
