"""Rational certificate for a seven-site Bell-fidelity improvement."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import factorial, isqrt

DENOMINATOR = 10**10
WEIGHTS = (1066475911, 1382428814, 1131873517, 1272452586,
           1272452586, 1131873517, 1382428814)
GAPS_TIMES_PI = (8553666173, 8582735759, 8560697460,
                6*DENOMINATOR-2*(8553666173+8582735759+8560697460),
                8560697460, 8582735759, 8553666173)
MISSED_WEIGHTS = (134740767, 332690596, 0,
                  DENOMINATOR-sum(WEIGHTS)-2*(134740767+332690596),
                  0, 332690596, 134740767)


def atan_series(x, terms):
    return sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(terms)), Q(0))


def cos_series(x, terms):
    return sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(terms)), Q(0))


def lower_sqrt(x, places=70):
    scale = 10**places
    integer = isqrt((x.numerator*scale*scale)//x.denominator)
    return Q(integer, scale)


def certify():
    assert sum(WEIGHTS)+sum(MISSED_WEIGHTS) == DENOMINATOR
    assert all(w >= 0 for w in (*WEIGHTS, *MISSED_WEIGHTS))
    assert sum(GAPS_TIMES_PI) == 6*DENOMINATOR
    assert all(0 <= g <= DENOMINATOR for g in GAPS_TIMES_PI)

    # Machin's identity and alternating-series enclosures.
    pi_lo = 16*atan_series(Q(1, 5), 58) - 4*atan_series(Q(1, 239), 59)
    pi_hi = 16*atan_series(Q(1, 5), 59) - 4*atan_series(Q(1, 239), 58)
    assert Q(3) < pi_lo < pi_hi < Q(22, 7)
    assert pi_hi-pi_lo < Q(1, 10**79)
    winding_hi = (1+Q(6, 7)+(1+cos_series(pi_lo/14, 25))/4)/4

    pop = sum(MISSED_WEIGHTS)
    result = []
    for e, wi_num in enumerate(WEIGHTS):
        i = Q(wi_num, DENOMINATOR)
        j = Q(WEIGHTS[(e+1) % 7], DENOMINATOR)
        delta_hi = pi_hi*(1-Q(GAPS_TIMES_PI[e], DENOMINATOR))
        assert 0 <= delta_hi <= 1
        # The chord uses cos(gap*pi) = -cos(delta). Bound eta below.
        cos_lo = cos_series(delta_hi, 24)
        chord_lo = lower_sqrt(i*i+j*j+2*i*j*cos_lo)
        eta_lo = lower_sqrt((i+j+chord_lo)/2)
        population = i+j+Q(pop-MISSED_WEIGHTS[e], DENOMINATOR)
        result.append((1+population+2*eta_lo)/4)

    assert winding_hi < Q(587718709, 10**9)
    assert min(result) > Q(587718788, 10**9)
    assert min(result)-winding_hi > Q(79, 10**9)
    return result, winding_hi


def full_state_check():
    """Independent high-precision partial traces of the full encoding."""
    import mpmath as mp

    mp.mp.dps = 85
    scale = mp.mpf(DENOMINATOR)
    n = len(WEIGHTS)
    amplitudes = [mp.mpc(0)]*(2**n)
    angle = mp.mpf(0)
    missed_labels = []
    for i in range(n):
        site = 1 << (n-1-i)
        amplitudes[site] = mp.sqrt(WEIGHTS[i]/(2*scale))
        amplitudes[(2**n-1)^site] = amplitudes[site]*mp.exp(mp.j*angle)
        angle += mp.pi*GAPS_TIMES_PI[i]/scale
        bits = [((j-i-1)%n)%2 for j in range(n)]
        label = sum(bit << (n-1-j) for j, bit in enumerate(bits))
        assert bits[i] == bits[(i+1)%n]
        assert all(bits[j] != bits[(j+1)%n] for j in range(n) if j != i)
        assert label.bit_count() == 3
        missed_labels.append(label)
        amplitudes[label] = mp.sqrt(MISSED_WEIGHTS[i]/scale)
    assert len(set(missed_labels)) == n
    assert abs(sum(abs(x)**2 for x in amplitudes)-1) < mp.mpf('1e-80')
    assert abs(angle-6*mp.pi) < mp.mpf('1e-80')
    assert amplitudes[0] == amplitudes[-1] == 0

    ref = [mp.mpc(0)]*(2**n)
    ref[0] = ref[-1] = 1/mp.sqrt(2)
    fidelity = []
    for i in range(n):
        j = (i+1)%n
        exterior = [k for k in range(n) if k not in (i,j)]
        pair = lambda index: 2*((index >> (n-1-i)) & 1) + ((index >> (n-1-j)) & 1)
        out = lambda index: sum(((index >> (n-1-k)) & 1) << t for t,k in enumerate(exterior))
        u = mp.matrix(4, 2**(n-2))
        v = mp.matrix(4, 2**(n-2))
        for index in range(2**n):
            u[pair(index),out(index)] = ref[index]
            v[pair(index),out(index)] = amplitudes[index]
        uu, vv, cross = u*u.H, v*v.H, u*v.H
        assert abs(uu[0,0]-mp.mpf('0.5')) < mp.mpf('1e-80')
        assert abs(uu[3,3]-mp.mpf('0.5')) < mp.mpf('1e-80')
        assert uu[1,1] == uu[2,2] == 0
        c = mp.matrix([[cross[row,col] for col in (1,2)] for row in (0,3)])
        eta = mp.sqrt(sum(abs(c[row,col])**2 for row in range(2) for col in range(2))
                      +2*abs(mp.det(c)))
        fidelity.append(mp.re((1+vv[1,1]+vv[2,2]+2*eta)/4))
    return fidelity


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--full-state', action='store_true',
                        help='Also compare with independent 85-digit partial traces (requires mpmath)')
    args = parser.parse_args()
    fidelity_lo, winding_hi = certify()
    print(f"Exact rational lower bound on candidate: {float(min(fidelity_lo)):.12f}")
    print(f"Exact rational upper bound on winding:   {float(winding_hi):.12f}")
    if args.full_state:
        import mpmath as mp

        states = full_state_check()
        for edge, fidelity in enumerate(states):
            bound = fidelity_lo[edge]
            assert abs(fidelity-mp.mpf(bound.numerator)/bound.denominator) < mp.mpf('1e-43')
            print(f"Pair {edge}: {mp.nstr(fidelity, 55)}")


if __name__ == '__main__':
    main()
