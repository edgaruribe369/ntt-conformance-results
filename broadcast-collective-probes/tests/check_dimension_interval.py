"""Check finite-interval and endpoint Fisher bounds for reference-free channel probes."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def output(d, theta, populations):
    """Construct the output directly from the axisymmetric channel parameters."""
    level = d / (d + 1)
    ret = level * (1 + theta)
    y = (level - 1) / d - level * theta
    c = d * y / (d - 1)
    beta = (1 - ret) / (d - 1)
    alpha = (d * ret - 1) / (d - 1) - c
    root = np.sqrt(populations)
    amplitude = np.outer(root, root)
    diagonal = np.diag(populations)
    eye = np.eye(d)
    state = beta * eye + alpha * diagonal + c * amplitude
    derivative = level / (d - 1) * (-eye + 2 * d * diagonal - d * amplitude)
    return state, derivative


def basis_fisher(d, theta):
    return d / ((1 + theta) * (1 - d * theta))


def rld(state, derivative):
    return np.trace(derivative @ np.linalg.solve(state, derivative))


def relative_entropy(first, second):
    p, first_vectors = np.linalg.eigh(first)
    q, second_vectors = np.linalg.eigh(second)
    second_log = (second_vectors * np.log(q)) @ second_vectors.T
    return p @ np.log(p) - np.trace(first @ second_log)


def binary_relative_entropy(d, left, right):
    scale = d / (d + 1)
    p, q = scale * (1 + left), scale * (1 + right)
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def polynomial_bound(d, theta, populations):
    gamma = (1 + d**2 * theta) / (1 - d * theta)
    lam = d * (d - 2) + d * gamma
    # Compute scaled elementary symmetric factors to stay finite.
    coefficients = np.array([1.])
    for population in populations:
        coefficients = np.convolve(coefficients, (1., lam * population))
    j = np.arange(2., d + 1)
    polynomial = j**2 - d * j + d - (gamma * j + d) / (d - 1 + gamma)
    return gamma / lam * (coefficients[2:] @ polynomial)


def main():
    rng = np.random.default_rng(91713)
    largest_excess = 0.
    largest_reconstruction_error = 0.
    largest_relative_entropy_excess = 0.
    tests = entropy_tests = strict_examples = 0

    for d in range(3, 17):
        e0 = np.eye(d)[0]
        flat = np.full(d, 1 / d)
        left_edge = -1 / d**2
        scales = (left_edge, 0., 0.18 / d, 0.67 / d, 0.9 / d)
        for theta in scales:
            for probabilities in (e0, flat):
                value = rld(*output(d, theta, probabilities))
                np.testing.assert_allclose(value, basis_fisher(d, theta), rtol=2e-12)
            for concentration in (0.23, 1., 6.):
                for populations in rng.dirichlet(np.full(d, concentration), size=18):
                    state, derivative = output(d, theta, populations)
                    value = rld(state, derivative)
                    upper = basis_fisher(d, theta)
                    largest_excess = max(largest_excess, value - upper)
                    assert value <= upper + 2e-10, (d, theta, value, upper)

                    # Reconstruct the raw Woodbury bracket difference without
                    # dividing by a factor that vanishes at the transition.
                    gamma = (1 + d**2 * theta) / (1 - d * theta)
                    lam = d * (d - 2 + gamma)
                    a = np.sum(populations / (1 + lam * populations))
                    scale = (1 - d * theta) / ((d + 1) * (d - 1))
                    normalizer = 1 / (4 * (d - 1)**2 * scale)
                    slope = 2 * d / (d - 1 + 2 * d * theta)
                    b_product = np.prod(1 + lam * populations)
                    predicted = (polynomial_bound(d, theta, populations) * normalizer * slope**2
                                 / ((1 - gamma * a) * b_product))
                    error = abs(value - upper - predicted)
                    largest_reconstruction_error = max(largest_reconstruction_error, error)
                    assert error < 2e-10
                    tests += 1

        for _ in range(25):
            left, right = rng.uniform(left_edge, 0.85 / d, size=2)
            populations = rng.dirichlet(np.full(d, rng.uniform(0.15, 3.)))
            first, second = output(d, left, populations)[0], output(d, right, populations)[0]
            classical = binary_relative_entropy(d, left, right)
            delta = relative_entropy(first, second) - classical
            largest_relative_entropy_excess = max(largest_relative_entropy_excess, delta)
            assert delta < 3e-12
            entropy_tests += 1
            for special in (e0, flat):
                special_first = output(d, left, special)[0]
                special_second = output(d, right, special)[0]
                np.testing.assert_allclose(relative_entropy(special_first, special_second),
                                           classical, atol=4e-12, rtol=2e-9)

        for count in range(2, d):
            intermediate = np.zeros(d)
            intermediate[:count] = 1 / count
            physical_left = -(d - 1 + 1 / d) / (2 * d - 1)
            width = left_edge - physical_left
            for fraction in (0.14, 0.48, 0.81):
                left = physical_left + fraction * width
                right = left + 0.12 * width
                first, first_derivative = output(d, left, intermediate)
                second, _ = output(d, right, intermediate)
                assert np.linalg.norm(first @ first_derivative - first_derivative @ first) < 1e-12
                measured = rld(first, first_derivative) - basis_fisher(d, left)
                gamma = (1 + d**2 * left) / (1 - d * left)
                lam = d * (d - 2 + gamma)
                scalar = -gamma * d**3 * (d + 1) * (d - count) * (count - 1)
                denominator = ((d - 1) * (1 - d * left)**3 * (d - 1 + gamma)
                               * (lam + count) * (lam + count * (1 - gamma)))
                np.testing.assert_allclose(measured, scalar / denominator, rtol=2e-11)
                assert measured > 0
                assert relative_entropy(first, second) > binary_relative_entropy(d, left, right)
                strict_examples += 1

    print(f'{tests} arbitrary-probe Fisher bounds, max excess {largest_excess:.3g}')
    print(f'Woodbury symmetric-polynomial reconstruction max error {largest_reconstruction_error:.3g}')
    print(f'{entropy_tests} pairwise relative entropy bounds, max excess {largest_relative_entropy_excess:.3g}')
    print(f'{strict_examples} commuting intermediate probes improve strictly below the transition')


if __name__ == '__main__':
    main()
