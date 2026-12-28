"""Small exact checks for a nonlattice three-level ancillary spectrum."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import product
from math import ceil, comb, exp, log, prod
import unittest

from check_rank_threshold import Spectrum, predicted_threshold


def exact_three_level(ground, middle, excited, copies):
    """Enumerate occupation counts and sort unnormalized integer eigenvalues."""
    groups = []
    ground_powers = [ground**j for j in range(copies+1)]
    middle_powers = [middle**j for j in range(copies+1)]
    excited_powers = [excited**j for j in range(copies+1)]
    for i in range(copies+1):
        other = copies-i
        top_multiplicity = comb(copies,i)
        for j in range(other+1):
            value = ground_powers[i]*middle_powers[j]*excited_powers[other-j]
            multiplicity = top_multiplicity*comb(other,j)
            groups.append((value,multiplicity))
    groups.sort(reverse=True)
    rank = mass = 0
    ranks, masses, values = [], [], []
    for eigenvalue, multiplicity in groups:
        rank += multiplicity
        mass += eigenvalue*multiplicity
        if values and values[-1] == eigenvalue:
            ranks[-1] = rank
            masses[-1] = mass
        else:
            ranks.append(rank)
            masses.append(mass)
            values.append(eigenvalue)
    assert rank == 3**copies and mass == (ground+middle+excited)**copies
    return Spectrum(rank,mass,ranks,masses,values)


def minimum_size(weights, k, a, b, upper):
    """Return the smallest register meeting the unit certificate by exact tests."""
    def evaluate(m):
        spectrum = exact_three_level(*weights,m)
        _,numerator = spectrum.optimum(k,a,b)
        return numerator,spectrum.denominator

    low, high = 0,upper
    while True:
        numerator,denominator = evaluate(high)
        if numerator <= denominator:
            break
        high *= 2
    while low < high:
        trial = (low+high)//2
        numerator,denominator = evaluate(trial)
        if numerator <= denominator:
            high = trial
        else:
            low = trial+1
    numerator,denominator = evaluate(low)
    prior,prior_denominator = evaluate(low-1)
    assert prior > prior_denominator and numerator <= denominator
    return low,exp(log(numerator)-log(denominator))


class NonlatticeCheck(unittest.TestCase):
    def test_product_masses(self):
        for m in range(6):
            spectrum = exact_three_level(5,3,1,m)
            exact = sorted((prod(seq) for seq in product((5,3,1),repeat=m)),reverse=True)
            cumulative = 0
            for r,weight in enumerate(exact):
                self.assertEqual(spectrum.prefix(r),cumulative)
                cumulative += weight
            self.assertEqual(spectrum.prefix(len(exact)),cumulative)

    def test_lattice_crosscheck(self):
        for m in range(25):
            self.assertEqual(exact_three_level(4,2,1,m),Spectrum.product(2,(1,1,1),m))


if __name__ == "__main__":
    weights = (5,3,1)
    gamma,c_star,R,edge = predicted_threshold(weights,.1,.5,0)
    print(f"nonlattice, weights={weights}, gamma={gamma:.8f}, c*={c_star:.8f}, "
          f"R={R:.8f}, log minimum degeneracy={edge:.8f}")
    print("series: j, k, m*, m*−gamma L, m*−gamma L−c*log L, ratio to tolerance")
    for j in (8,16,32,64):
        L = 10*j*log(2)
        k = ceil(L)
        prediction = gamma*L+c_star*log(L)
        m,ratio = minimum_size(weights,k,2**j,2**(5*j),ceil(prediction+5))
        print(f"{j:4d} {k:5d} {m:5d} {m-gamma*L:10.5f} {m-prediction:10.5f} {ratio:.8f}")
