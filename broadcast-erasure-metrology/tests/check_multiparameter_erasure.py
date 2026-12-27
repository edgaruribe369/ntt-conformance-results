"""Independent matrix checks for the joint Fisher and heralded-erasure results."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def probes(dimension, columns, weights):
    """Return the center derivatives for a purification and its erased reference."""
    rank = len(weights)
    components = columns * np.sqrt(weights)
    probe = components.reshape(-1)
    density = np.outer(probe, probe.conj())
    dephased = np.zeros_like(density)
    for index, row in enumerate(components):
        block = slice(index * rank, (index + 1) * rank)
        dephased[block, block] = np.outer(row, row.conj())
    reference = np.diag(weights)
    center = np.kron(np.eye(dimension) / dimension, reference)
    alive = np.stack((dephased - center, density - dephased))
    system = components @ components.conj().T
    diagonal = np.diag(np.diag(system))
    erased = np.stack((diagonal - np.eye(dimension) / dimension, system - diagonal))
    return center, alive, np.eye(dimension) / dimension, erased


def sld_diagonal(center, tangents):
    """Direct SLD Fisher matrix when the supplied center is diagonal."""
    eigenvalues = np.diag(center).real
    denominator = eigenvalues[:, None] + eigenvalues[None, :]
    return 2 * np.real(np.einsum(
        'aij,bij,ij->ab', tangents.conj(), tangents, 1 / denominator
    ))


def endpoint_information(dimension, rank, retention):
    """Rows are coordinate/Fourier information at ranks one and full budget."""
    return np.array([
        [dimension - 1., 0.],
        [0., dimension - 1.],
        [
            retention * (dimension - 1) + (1 - retention) * (dimension / rank - 1),
            retention * dimension * (rank - 1)
        ],
        [
            retention * (rank - 1),
            retention * rank * (dimension - 1) + (1 - retention) * (dimension / rank - 1)
        ],
    ])


def flat_columns(dimension, rank, support):
    """A rank-r tight frame over the first support coordinates."""
    rows = np.arange(support)[:, None]
    modes = np.arange(rank)[None, :]
    frame = np.exp(2j * np.pi * rows * modes / support) / np.sqrt(support)
    result = np.zeros((dimension, rank), dtype=complex)
    result[:support, :] = frame
    return result


def projector_statistics(center, tangents, projectors):
    """Evaluate one common classical measurement, dropping zero projectors."""
    probabilities = np.einsum('ij,kji->k', center, projectors).real
    slopes = np.einsum('aij,kji->ka', tangents, projectors).real
    assert np.isclose(probabilities.sum(), 1.0)
    assert np.max(np.abs(slopes.sum(axis=0))) < 3e-12
    keep = probabilities > 1e-13
    return probabilities[keep], slopes[keep, :]


def verify_random_upper_bound():
    rng = np.random.default_rng(527901)
    compared = 0
    maximum_excess = 0.
    for dimension in range(2, 11):
        for budget in range(1, dimension + 1):
            for _ in range(12):
                rank = int(rng.integers(1, budget + 1))
                matrix = rng.normal(size=(dimension, rank)) + 1j * rng.normal(size=(dimension, rank))
                columns = np.linalg.qr(matrix)[0]
                weights = rng.dirichlet(rng.choice([.1, 1., 6.]) * np.ones(rank))
                retention = rng.random()
                center, alive, erased_center, erased = probes(dimension, columns, weights)
                information = (retention * sld_diagonal(center, alive)
                               + (1 - retention) * sld_diagonal(erased_center, erased))
                assert abs(information[0, 1]) < 2e-12
                directions = np.vstack((np.eye(2), np.ones(2), rng.lognormal(0., 2., (7, 2))))
                exact = (endpoint_information(dimension, budget, retention) @ directions.T).max(axis=0)
                measured = np.diag(information) @ directions.T
                excess = float(np.max(measured - exact))
                maximum_excess = max(maximum_excess, excess)
                assert excess < 2e-9, (dimension, budget, rank, retention, excess)
                compared += len(directions)
                padded = np.pad(weights, (0, budget - rank))
                pair_sum = padded[:, None] + padded[None, :]
                harmonic_sum = np.sum(np.divide(
                    2 * np.outer(padded, padded), pair_sum,
                    where=pair_sum > 0, out=np.zeros_like(pair_sum)
                ))
                assert harmonic_sum <= budget + 1 - budget * np.dot(weights, weights) + 1e-12
    print(f"{compared} arbitrary-probe directional bounds; maximum excess {maximum_excess:.3g}.")


def verify_joint_readouts():
    clean_cases = noisy_cases = 0
    largest_residual = 0.
    for dimension in range(2, 11):
        for rank in range(1, dimension + 1):
            for support in range(rank, dimension + 1):
                columns = flat_columns(dimension, rank, support)
                weights = np.ones(rank) / rank
                center, alive, erased_center, erased = probes(dimension, columns, weights)
                keep = columns.reshape(-1) / np.sqrt(rank)
                target = np.outer(keep, keep.conj())
                dephased = alive[0] + center
                matching = support * dephased
                assert np.linalg.norm(matching @ matching - matching) < 1e-11
                projectors = np.stack((target, matching - target, np.eye(dimension * rank) - matching))
                probabilities, slopes = projector_statistics(center, alive, projectors)
                measured = slopes.T @ (slopes / probabilities[:, None])
                expected = np.diag([dimension * rank / support - 1.,
                                    dimension * rank - dimension * rank / support])
                largest_residual = max(largest_residual, float(np.max(np.abs(measured - expected))))
                assert np.allclose(measured, expected, rtol=1e-10, atol=1e-11)
                clean_cases += 1

                if support not in (rank, dimension):
                    continue
                system_projector = columns @ columns.conj().T
                lost_p, lost_grad = projector_statistics(
                    erased_center, erased, np.stack((system_projector, np.eye(dimension) - system_projector))
                )
                for retention in (.19, .61, .91):
                    probs = np.r_[retention * probabilities, (1 - retention) * lost_p]
                    grad = np.concatenate((
                        np.c_[retention * slopes, probabilities],
                        np.c_[(1 - retention) * lost_grad, -lost_p],
                    ))
                    fisher = grad.T @ (grad / probs[:, None])
                    expected = endpoint_information(dimension, rank, retention)
                    endpoint = 2 if support == rank else 3
                    assert np.allclose(fisher[:2, :2], np.diag(expected[endpoint]))
                    assert np.max(np.abs(fisher[:2, 2])) < 1e-11
                    assert np.isclose(fisher[2, 2], 1 / (retention * (1 - retention)))
                    noisy_cases += 1
    print(f"Verified {clean_cases} discrete common readouts; max clean residual {largest_residual:.3g}.")
    print(f"Verified {noisy_cases} joint erasure readouts including retention-score orthogonality.")


def verify_thresholds():
    cases = 0
    for dimension in range(2, 21):
        for rank in range(2, dimension + 1):
            critical = 1 / (rank + 1)
            other_critical = dimension / (dimension * (rank + 1) - rank)
            for retention in (max(0., critical - .00001), critical, critical + .00001, .8):
                ends = endpoint_information(dimension, rank, retention)
                advantage = ends[2:, :].sum(axis=1) - (dimension - 1)
                assert np.allclose(
                    advantage,
                    dimension * (1 - 1 / rank) * ((rank + 1) * retention - 1)
                )
                assert (ends[3, 1] > dimension - 1 + 1e-12) == (retention > other_critical + 1e-12)
                if retention > critical:
                    coordinate_boundary = retention * rank / (1 - retention)
                    fourier_boundary = (dimension - retention * (dimension * (rank + 1) - rank)) / (retention * rank)
                    assert np.isclose((ends @ [coordinate_boundary, 1])[0],
                                      (ends @ [coordinate_boundary, 1])[2])
                    if fourier_boundary > 0:
                        assert np.isclose((ends @ [fourier_boundary, 1])[1],
                                          (ends @ [fourier_boundary, 1])[3])
                cases += 1
    print(f"Verified {cases} exact erasure thresholds and directional transition identities.")


if __name__ == '__main__':
    verify_random_upper_bound()
    verify_joint_readouts()
    verify_thresholds()
