"""Exact ranked spectral masses and the predicted logarithmic correction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_left
from dataclasses import dataclass
from math import ceil, exp, inf, log
import unittest


@dataclass(frozen=True)
class Spectrum:
    """Coefficients at attainable total energies in an integer Gibbs spectrum."""

    dimension: int
    denominator: int
    cumulative_ranks: list[int]
    cumulative_masses: list[int]
    weights: list[int]

    @classmethod
    def product(cls, base, degeneracies, copies):
        """Use coefficients of a finite generating polynomial raised to copies.

        Single-copy energy i has degeneracies[i] states, each of weight
        base**(last_i-i). The product unnormalized mass is an integer.
        """
        if base < 2 or copies < 0 or not degeneracies or min(degeneracies) < 0:
            raise ValueError("need a positive integer lattice Gibbs spectrum")
        if not degeneracies[0] or not degeneracies[-1]:
            raise ValueError("the lowest and highest levels must be occupied")
        degree = len(degeneracies) - 1
        if not degree:
            raise ValueError("need a nonuniform spectrum")
        terms = [(i, mult) for i, mult in enumerate(degeneracies) if i and mult]
        coefficients = [degeneracies[0] ** copies]
        dimension = sum(degeneracies) ** copies
        denominator = sum(mult * base ** (degree-i)
                          for i, mult in enumerate(degeneracies)) ** copies
        rank = mass = 0
        cumulative_ranks, cumulative_masses, weights = [], [], []
        weight = base ** (degree*copies)
        # Differentiate P**copies, multiply by P, then compare coefficients.
        for energy in range(degree*copies + 1):
            if energy:
                numerator = sum(
                    ((copies+1)*gap-energy)*mult*coefficients[energy-gap]
                    for gap, mult in terms if gap <= energy
                )
                coefficient, remainder = divmod(numerator, energy*degeneracies[0])
                assert remainder == 0 and coefficient >= 0
                coefficients.append(coefficient)
            count = coefficients[energy]
            if count:
                rank += count
                mass += count*weight
                cumulative_ranks.append(rank)
                cumulative_masses.append(mass)
                weights.append(weight)
            weight //= base
        assert (rank,mass) == (dimension,denominator)
        return cls(dimension,denominator,cumulative_ranks,cumulative_masses,weights)

    def prefix(self, rank):
        """Return the numerator of the total mass of the highest rank states."""
        assert 0 <= rank <= self.dimension
        if rank == 0:
            return 0
        idx = bisect_left(self.cumulative_ranks, rank)
        preceding_rank = self.cumulative_ranks[idx-1] if idx else 0
        preceding_mass = self.cumulative_masses[idx-1] if idx else 0
        return preceding_mass+(rank-preceding_rank)*self.weights[idx]

    def suffix(self, rank):
        return self.denominator-self.prefix(self.dimension-rank)

    def optimum(self, k, a, b):
        """Return (best rank, cost numerator) for a(1-g)+b f, all exactly."""
        if k < 2 or min(a,b) <= 0:
            raise ValueError("need k >= 2 and positive costs")
        batch, cap = k-1, self.dimension//k
        breakpoints = {0,cap}
        for boundary in self.cumulative_ranks[:-1]:
            reverse = self.dimension-boundary
            batch_crossing = reverse//batch
            for r in (boundary,batch_crossing,batch_crossing+1):
                if r < cap:
                    breakpoints.add(r)
        # The discrete increment only changes at these shell boundaries.
        candidates = sorted(breakpoints)
        low, high = 0, len(candidates)-1
        while low < high:
            index = (low+high)//2
            rank = candidates[index]
            good = self.prefix(rank+1)-self.prefix(rank)
            filler = self.suffix(batch*(rank+1))-self.suffix(batch*rank)
            if b*filler < a*good:
                low = index+1
            else:
                high = index
        rank = candidates[low]
        return rank, a*(self.denominator-self.prefix(rank))+b*self.suffix(batch*rank)


def tilted(weights, theta):
    energies = [-log(w/sum(weights)) for w in weights]
    log_masses = [-theta*x for x in energies]
    shift = max(log_masses)
    masses = [exp(x-shift) for x in log_masses]
    normalization = sum(masses)
    mean = sum(x*w for x,w in zip(energies,masses))/normalization
    entropy = log(normalization)-sum((x-shift)*w for x,w in zip(log_masses,masses))/normalization
    return entropy,mean


def tilt_at_entropy(weights, entropy, top):
    low, high = (0.0,1.0) if top else (-1.0,0.0)
    if not top:
        while tilted(weights,low)[0]>entropy:
            low *= 2
    for _ in range(60):
        theta = (low+high)/2
        if (tilted(weights,theta)[0]>entropy) == top:
            low = theta
        else:
            high = theta
    theta = (low+high)/2
    return theta,tilted(weights,theta)[1]


def predicted_threshold(weights, a, b, beta, kappa=1):
    """Compute gamma, c* and the rate-crossing rank entropy in natural units."""
    if not 0 <= beta or not 0 < a < b:
        raise ValueError("need beta >= 0 and 0 < a < b")
    low, high = tilted(weights,1)[0],log(len(weights))
    xmax = log(sum(weights)/min(weights))
    edge = log(weights.count(min(weights)))

    def at_entropy(entropy):
        theta,t = tilt_at_entropy(weights,entropy,True)
        eta,u = tilt_at_entropy(weights,entropy,False) if entropy>edge else (-inf,xmax)
        return theta,eta,t-entropy,u-entropy

    for _ in range(56):
        entropy = (low+high)/2
        _,_,U,V = at_entropy(entropy)
        if (beta+b)*U < (beta+a)*V:
            low = entropy
        else:
            high = entropy
    entropy = (low+high)/2
    theta,eta,U,V = at_entropy(entropy)
    A = (1-theta)/theta
    B = 1-1/eta
    offset = .5/A+(.5 if eta == -inf else .5/B)
    return (beta+a)/U,(kappa-offset)/(U/A+V/B),entropy,edge


def minimum_feasible(base, degeneracies, k, a, b, target_denominator, upper, target_numerator=1):
    """Find exact minimum m with envelope <= target_numerator/target_denominator."""
    low, high = 0, max(1,upper)

    def rank_and_bounds(m):
        spectrum = Spectrum.product(base,degeneracies,m)
        rank,cost = spectrum.optimum(k,a,b)
        denominator = target_numerator*spectrum.denominator
        return rank,cost*target_denominator,denominator

    while True:
        _, cost, denominator = rank_and_bounds(high)
        if cost <= denominator:
            break
        high *= 2
    while low < high:
        m = (low+high)//2
        _,cost,denominator = rank_and_bounds(m)
        if cost <= denominator:
            high = m
        else:
            low = m+1
    rank,cost,denominator = rank_and_bounds(low)
    assert cost <= denominator
    if low:
        _,previous_cost,previous_denominator = rank_and_bounds(low-1)
        assert previous_cost > previous_denominator
    return low,(rank,cost,denominator)


def print_examples():
    examples = {
        "binary": (1,0,1),
        "three-level": (1,1,1),
        "tied minimum": (1,0,0,0,0,0,4),
    }
    for name, degeneracies in examples.items():
        base = 2
        degree = len(degeneracies)-1
        weights = [base**(degree-i) for i,d in enumerate(degeneracies) for _ in range(d)]
        gamma,c_star,R,edge = predicted_threshold(weights,.1,.5,0)
        print(f"{name}, weights={weights}, gamma={gamma:.8f}, c*={c_star:.8f}, "
              f"R={R:.8f}, log minimum degeneracy={edge:.8f}")
        print("series: j, k, m*, m*−gamma L, m*−gamma L−c*log L, ratio to tolerance")
        for j in (8,32,128,384):
            L = 10*j*log(2)
            k = ceil(L)
            a,b = 2**j,2**(5*j)
            prediction = gamma*L+c_star*log(L)
            m,(rank,cost,denominator) = minimum_feasible(
                base,degeneracies,k,a,b,1,ceil(prediction+10))
            ratio = exp(log(cost)-log(denominator))
            print(f"{j:4d} {k:5d} {m:5d} {m-gamma*L:10.5f} "
                  f"{m-prediction:10.5f} {ratio:.8f}")
            if R < edge:
                # The filler fits in minimum-eigenvalue states and each has mass numerator 1.
                spectrum = Spectrum.product(base,degeneracies,m)
                assert spectrum.suffix((k-1)*rank)==(k-1)*rank


def print_plateau_boundary():
    """Test the exact rate crossing at log(4) for weights [64,1,1,1,1]."""
    # At theta=1/3, the tilted probabilities are (1/2,1/8,1/8,1/8,1/8).
    # Take a=log(17/8), b=log(17), beta=0. Then gamma=1 and the
    # rate crossing lies exactly at the minimum-eigenvalue rank exponent.
    U,V = log(17/8),log(17)
    c_star = .25/(U/2+V)
    degeneracies = (1,0,0,0,0,0,4)
    print(f"plateau boundary, gamma=1, c*={c_star:.8f}")
    print("series: L, m*, m*−L−c*log L, filler rank / minimum-eigenvalue rank")
    for L in (32,128,512,2048):
        prediction = L+c_star*log(L)
        m,(rank,_,_) = minimum_feasible(
            2,degeneracies,L,17**L,136**L,1,ceil(prediction+3),8**L)
        ratio = (L-1)*rank/4**m
        print(f"{L:4d} {m:5d} {m-prediction:10.5f} {ratio:.8f}")


class RankChecks(unittest.TestCase):
    def test_exact_spectra_and_costs(self):
        from itertools import product
        from math import prod
        for d in ((1,0,1), (1,1,1), (1,0,0,4), (2,1,0,1)):
            degree = len(d)-1
            weights = [2**(degree-i) for i,t in enumerate(d) for _ in range(t)]
            for m in range(5):
                spectrum = Spectrum.product(2,d,m)
                exact = sorted((prod(word) for word in product(weights,repeat=m)),reverse=True)
                cumulative = [0]
                for x in exact:
                    cumulative.append(cumulative[-1]+x)
                for r,total in enumerate(cumulative):
                    self.assertEqual(spectrum.prefix(r),total)
                    self.assertEqual(spectrum.suffix(r),cumulative[-1]-cumulative[len(exact)-r])
                for k in (2,3,5,20):
                    for a,b in ((1,1),(1,2),(2,1),(1,10**5),(9,11)):
                        costs = [a*(cumulative[-1]-cumulative[r])+
                                 b*(cumulative[-1]-cumulative[len(exact)-(k-1)*r])
                                 for r in range(len(exact)//k+1)]
                        rank,cost = spectrum.optimum(k,a,b)
                        self.assertEqual(cost,min(costs))
                        self.assertEqual(rank,costs.index(min(costs)))

    def test_saturation_and_polynomial_overrun(self):
        for m in (16,64,256):
            d = (1,0,0,0,0,0,4)
            spectrum = Spectrum.product(2,d,m)
            edge = 4**m
            self.assertEqual(spectrum.suffix(edge),edge)
            overrun = edge*m
            # Three exceptional symbols suffice at each tested size. Their
            # individual probability is 2**18 times the minimum.
            self.assertLessEqual(spectrum.suffix(overrun),2**18*overrun)
            self.assertGreater(spectrum.suffix(overrun),overrun)

    def test_predicted_coefficients(self):
        for weights,gamma,c_star in (
            ([4,1],1.1854708072342672,3.718214712943326),
            ([4,2,1],1.7076571002460865,5.044623860550252),
            ([64,1,1,1,1],.17068978934728668,.05252908454896872),
        ):
            result = predicted_threshold(weights,.1,.5,0)
            self.assertAlmostEqual(result[0],gamma,places=12)
            self.assertAlmostEqual(result[1],c_star,places=11)


if __name__ == "__main__":
    print_examples()
    print_plateau_boundary()
