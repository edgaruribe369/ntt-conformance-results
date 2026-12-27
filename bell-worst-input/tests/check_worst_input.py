"""Validate the worst-input optimum using full Choi primal/dual bounds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import sqrt

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def coefficients(count, r, s):
    """Correct-bit probabilities for each input and positive coherence."""
    factor = (count-1)/count
    return (1-factor*r, 1-factor*s,
            (sqrt((1-r)*s)+sqrt(r*(1-s)))/sqrt(count))


def fidelity(z, terms):
    zero, one, coherence = terms
    return (1-z)**2*zero+z*z*one+2*z*(1-z)*coherence


def slope(z, terms):
    zero, one, coherence = terms
    return -2*(1-z)*zero+2*z*one+2*(1-2*z)*coherence


def face_optimum(count, z, fixed, cap):
    """Best signal low-sector mass s given r and a cap on s."""
    if cap == 0 or fixed == 1:
        return 0.
    cost = (count-1)*z/(1-z)
    if fixed == 0:
        return min(cap, count/cost**2)
    lo, hi = 0., cap
    for _ in range(55):
        mass = (lo+hi)/2
        if mass in (lo, hi):
            break
        derivative = sqrt(count)*(
            sqrt((1-fixed)/mass)-sqrt(fixed/(1-mass))) - cost
        if derivative > 0:
            lo = mass
        else:
            hi = mass
    result = (lo+hi)/2
    return cap if cap-result < 2e-15 else result


def fixed_input_optimum(count, z, cap_zero, cap_one):
    """Check interior KKT candidates and every face of the rectangle."""
    candidates = [
        (0., face_optimum(count, z, 0., cap_one)),
        (cap_zero, face_optimum(count, z, cap_zero, cap_one)),
        (face_optimum(count, 1-z, 0., cap_zero), 0.),
        (face_optimum(count, 1-z, cap_one, cap_zero), cap_one),
    ]
    bias = ((1-z)/z)**2
    r = (count/bias-1)/(count**2-1)
    s = (count*bias-1)/(count**2-1)
    if 0 <= r <= cap_zero and 0 <= s <= cap_one:
        candidates.append((r, s))
    return max(candidates, key=lambda pair: fidelity(z, coefficients(count, *pair)))


def solve(count, leakage_zero, leakage_one):
    """Bisection for the minimizing diagonal input of the convex envelope."""
    cap_zero = min(1., count*leakage_zero/(count-1))
    cap_one = min(1., count*leakage_one/(count-1))
    lo, hi = 0., 1.
    for _ in range(55):
        z = (lo+hi)/2
        r, s = fixed_input_optimum(count, z, cap_zero, cap_one)
        terms = coefficients(count, r, s)
        change = slope(z, terms)
        if abs(change) < 1e-15:
            break
        if change < 0:
            lo = z
        else:
            hi = z
    return z, r, s


@lru_cache(maxsize=None)
def counts(count):
    return np.array([word.bit_count() for word in range(2**count)])


def dicke(count, weight):
    support = counts(count) == weight
    return support.astype(float)/sqrt(sum(support))


def endpoint_choi(count, r, s):
    """Unnormalized input-reference/output Choi operator."""
    choi = np.zeros((2**(count+1),)*2)
    for weight, a, b in ((0, 1-r, s), (count-1, r, 1-s)):
        word = np.r_[sqrt(a)*dicke(count, weight), sqrt(b)*dicke(count, weight+1)]
        choi += np.outer(word, word)
    return choi


def marginal_choi(count, choi, site):
    tensor = choi.reshape((2,)*(2*(count+1)))
    retained = (0, 1+site, count+1, count+2+site)
    outside = tuple(i for i in range(count+1) if i not in retained)
    permutation = retained+outside+tuple(i+count+1 for i in outside)
    square = np.transpose(tensor, permutation).reshape(4, 4, 2**(count-1), 2**(count-1))
    return np.trace(square, axis1=2, axis2=3)


def fidelity_for_state(choi, state):
    """Kraus trace formula, evaluated directly in the Choi convention."""
    amplitudes = state.T.reshape(4)
    return np.vdot(amplitudes, choi@amplitudes).real


def full_objective(count, z):
    """Sum of k diagonal-input fidelity observables, on the full Choi space."""
    size = 2**count
    A, B, T = (1-z)**2, z*z, z*(1-z)
    cost = np.diag(np.r_[A*(count-counts(count)), B*counts(count)])
    for word in range(size):
        for site in range(count):
            bit = 1 << site
            if not word & bit:
                other = size+word+bit
                cost[word, other] = cost[other, word] = T
    return cost


def dual_parameters(count, z, r, s, leakage_zero, leakage_one):
    """Affine norm intercepts and leakage multipliers, or projected caps."""
    d = count-1
    A, B, T = (1-z)**2, z*z, z*(1-z)
    if r == 0 and s == 0:
        return count*A, count*B, np.inf, np.inf
    if s == 0 or r == 1:
        beta, alpha, lam_one, lam_zero = dual_parameters(
            count, 1-z, s, r, leakage_one, leakage_zero
        )
        return alpha, beta, lam_zero, lam_one
    if r == 0:
        u, v = sqrt(count*s), sqrt(count/s)
        if s == 1:
            # This scalar optimum may use a slack signal cap.
            return count*A+T*u, B+T*v, np.inf if leakage_zero == 0 else 0., 0.
        return count*A+T*u, count*B, np.inf, T*v/d-B
    u0 = sqrt(count*s/(1-r))
    uh = sqrt(count*(1-s)/r)
    v0, vh = count/u0, count/uh
    return count*A+T*u0, count*B+T*vh, T*(uh-u0)/d-A, T*(v0-vh)/d-B


def kraus_choi(operators):
    words = [op.T.reshape(4) for op in operators]
    return sum(np.outer(word, word.conj()) for word in words)


def verify_diamond(reduced, state, expected):
    """Channel-difference certificate: CP upper bound and trace-norm witness."""
    p0, p1 = reduced[0, 0], reduced[3, 3]
    c = reduced[0, 3]
    k0 = np.diag([sqrt(p0), c/sqrt(p0)])
    k1 = np.diag([0., sqrt(max(0., p1-c*c/p0))])
    jump_zero = np.array([[0., 0.], [sqrt(reduced[1, 1]), 0.]])
    jump_one = np.array([[0., sqrt(reduced[2, 2])], [0., 0.]])
    require(np.allclose(kraus_choi([k0, k1, jump_zero, jump_one]), reduced,
                        rtol=0, atol=3e-14), "Kraus reconstruction fails")
    t = sqrt(expected)
    a, b = np.trace(state@k0)/t, np.trace(state@k1)/t
    combined = a*k0+b*k1
    residual = -b*k0+a*k1
    require(np.linalg.eigvalsh(combined-t*np.eye(2))[0] >= -2e-12,
            "First-order stationarity does not certify the channel norm")
    psi = [combined-t*np.eye(2), residual, jump_zero, jump_one]
    gram = sum(op.T@op for op in psi)
    require(np.linalg.eigvalsh(gram)[-1] <= 1-expected+2e-12,
            "The centered Kraus norm exceeds the claimed norm")
    identity_choi = kraus_choi([np.eye(2)])
    normalizer = np.kron(np.eye(2), gram)
    delta = reduced-identity_choi
    reconstructed = kraus_choi(psi)-(normalizer@identity_choi+identity_choi@normalizer)/2
    require(np.allclose(delta, reconstructed, rtol=0, atol=3e-14),
            "Centered CP decomposition does not match the Choi difference")
    purifier = np.kron(np.diag(np.sqrt(np.diag(state))), np.eye(2))
    distance = np.sum(abs(np.linalg.eigvalsh(purifier@delta@purifier)))/2
    require(abs(distance-(1-expected)) < 2e-12,
            "The worst-fidelity input does not witness the claimed norm")


def verify(count, leakage_zero, leakage_one, sample_states):
    z, r, s = solve(count, leakage_zero, leakage_one)
    terms = coefficients(count, r, s)
    expected = fidelity(z, terms)
    require(abs(slope(z, terms)) < 2e-10, "The chosen input is not stationary")
    choi = endpoint_choi(count, r, s)
    size = 2**count
    input_matrix = np.trace(choi.reshape(2, size, 2, size), axis1=1, axis2=3)
    require(np.allclose(input_matrix, np.eye(2), rtol=0, atol=2e-14),
            "The Choi matrix is not trace-preserving")
    for site in range(count):
        reduced = marginal_choi(count, choi, site)
        require(-2e-14 <= reduced[1, 1] <= leakage_zero+2e-14,
                "Logical zero exceeds its leakage cap")
        require(-2e-14 <= reduced[2, 2] <= leakage_one+2e-14,
                "Logical one exceeds its leakage cap")
        minimum_state = np.diag([1-z, z])
        require(abs(fidelity_for_state(reduced, minimum_state)-expected) < 2e-14,
                "The purported worst input fails to attain the value")
        verify_diamond(reduced, minimum_state, expected)
        for state in sample_states:
            value = fidelity_for_state(reduced, state)
            local_z = state[1,1].real
            population_delta = 2-terms[0]-terms[1]
            prediction = fidelity(local_z, terms)+population_delta*abs(state[0,1])**2
            require(abs(value-prediction) < 3e-14, "General-input Choi formula differs")
            require(value >= expected-2e-14, "A sampled input violates the guarantee")

    check_dual(count, leakage_zero, leakage_one, z, r, s, expected, choi)

    bell_r, bell_s = fixed_input_optimum(
        count, .5, min(1., count*leakage_zero/(count-1)),
        min(1., count*leakage_one/(count-1))
    )
    bell_terms = coefficients(count, bell_r, bell_s)
    a0, a1, c = bell_terms
    z_bell = np.clip((a0-c)/(a0+a1-2*c), 0., 1.)
    return expected, fidelity(z_bell, bell_terms)


def check_dual(count, leakage_zero, leakage_one, z, r, s, expected, choi):
    size = 2**count
    alpha, beta, lam_zero, lam_one = dual_parameters(
        count, z, r, s, leakage_zero, leakage_one
    )
    if not np.isfinite(lam_zero):
        require(leakage_zero == 0, "Dual projection requires an exact cap")
    if not np.isfinite(lam_one):
        require(leakage_one == 0, "Dual projection requires an exact cap")
    require(lam_zero >= -2e-10 and lam_one >= -2e-10,
            "A leakage multiplier is negative")
    all_words = np.arange(size)
    keep_zero, keep_one = all_words, size+all_words
    upper = alpha+beta
    if np.isfinite(lam_zero):
        diagonal_zero = alpha+lam_zero*counts(count)
        upper += count*lam_zero*leakage_zero
    else:
        keep_zero, diagonal_zero = [0], [alpha]
    if np.isfinite(lam_one):
        diagonal_one = beta+lam_one*(count-counts(count))
        upper += count*lam_one*leakage_one
    else:
        keep_one, diagonal_one = [2*size-1], [beta]
    keep = np.r_[keep_zero, keep_one]
    cost = full_objective(count, z)
    slack = np.diag(np.r_[diagonal_zero, diagonal_one])-cost[np.ix_(keep, keep)]
    scale = np.sqrt(np.maximum(np.diag(slack), 1e-12))
    eigenvalue = np.linalg.eigvalsh(slack/np.outer(scale, scale))[0]
    require(eigenvalue >= -2e-9, "Full-basis dual slack fails PSD")
    require(abs(np.sum(choi*cost)-count*expected) < 2e-13, "Wrong Choi primal score")
    require(abs(upper-count*expected) < 2e-10, "Primal-dual gap exceeds tolerance")

def check_biased_fixed_inputs():
    """Exercise both opposite-corner certificates, including slack zero mass."""
    corners = 0
    runs = 0
    for count in range(2, 7):
        for z in (.001, .025, .2, .5, .8, .975, .999):
            for zero, one in ((.0001, 1.), (1., .0001), (.03, .07), (1., 1.)):
                d = count-1
                r, s = fixed_input_optimum(count, z, min(1., count*zero/d), min(1., count*one/d))
                choi = endpoint_choi(count, r, s)
                expected = fidelity(z, coefficients(count, r, s))
                check_dual(count, zero, one, z, r, s, expected, choi)
                runs += 1
                corners += (r, s) in ((0., 1.), (1., 0.))
    require(corners > 0, "Fixed-input opposite corners were not tested")
    return runs, corners


def sample_density_matrices():
    rng = np.random.default_rng(60623)
    samples = [np.diag([1.,0.]), np.diag([0.,1.]), np.eye(2)/2]
    for _ in range(15):
        amplitudes = rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        mixture = amplitudes@amplitudes.conj().T
        samples.append(mixture/np.trace(mixture))
    return samples


def main():
    cases = 0
    states = sample_density_matrices()
    for count in range(2, 8):
        plateau = (count-1)/(count*(count+1))
        caps = np.minimum(1., plateau*np.array([0., 1e-5, .03, .2, .7, 1., 2., 12.]))
        caps = np.unique(caps)
        for zero in caps:
            for one in caps:
                worst, bell_actual = verify(count, zero, one, states)
                require(worst >= bell_actual-2e-12, "Bell candidate violates optimum")
                cases += 1
    print(f"{cases} full-basis worst-input primal/dual certificates passed")
    biased, corners = check_biased_fixed_inputs()
    print(f"{biased} additional fixed-input certificates, including {corners} opposite corners")
    print(f"Checked {len(states)} additional logical input density matrices on each receiver")
    print("Centered completely positive norm bounds matched trace-distance witnesses")
    for count, zero, one in ((2, 0., 1.), (4, .02, .2), (4, .015, .375)):
        worst, bell_actual = verify(count, zero, one, states)
        print(f"k={count}, caps ({zero:g}, {one:g}): minimax {worst:.9f}, "
              f"Bell optimizer's minimum {bell_actual:.9f}")


if __name__ == "__main__":
    main()
