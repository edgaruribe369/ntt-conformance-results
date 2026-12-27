"""Compare exact Gram/Dicke reconstruction to phase-averaged raw Choi states."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np

from check_qudit_frontier import words


def occupation(words_by_site, dimension):
    return np.eye(dimension, dtype=int)[words_by_site].sum(axis=1)


def normalized_factor(isometry, dimension):
    return isometry.transpose(2,0,1).reshape(dimension*isometry.shape[0], -1)/np.sqrt(dimension)


def marginal(dimension, count, factor, site):
    shape = (dimension,)*(count+1) + (-1,)
    reduced = np.moveaxis(factor.reshape(shape), site, 1).reshape(dimension**2,-1)
    return reduced @ reduced.conj().T


def twirl_marginal(matrix, dimension):
    twirled = np.diag(np.diag(matrix))
    same_symbol = np.arange(dimension)*(dimension+1)
    twirled[np.ix_(same_symbol,same_symbol)] = matrix[np.ix_(same_symbol,same_symbol)]
    return twirled


def reconstruct(isometry, dimension, count):
    output_words = words(dimension,count)
    output_counts = occupation(output_words,dimension)
    residual_counts = occupation(words(dimension,count-1),dimension)
    charges = np.unique(residual_counts,axis=0)
    environment_size = isometry.shape[1]
    tensor = isometry.reshape((dimension,)*count + (environment_size,dimension))
    site_deletions = [
        [np.take(tensor[..., i], i, axis=site).reshape(-1,environment_size)
            for site in range(count)]
        for i in range(dimension)
    ]
    blocks = []
    for charge in charges:
        residual = np.all(residual_counts == charge,axis=1)
        same_label_vectors = []
        for i in range(dimension):
            vector = np.concatenate(
                [matrix[residual,:].ravel() for matrix in site_deletions[i]]
            )/np.sqrt(charge[i]+1)
            same_label_vectors.append(vector)
        deleted = np.stack(same_label_vectors)
        gram = deleted @ deleted.conj().T
        values, vectors = np.linalg.eigh(gram)
        assert values.min() > -2e-14
        factor = vectors*np.sqrt(np.maximum(0,values))
        block = np.zeros((dimension**count,dimension,dimension),complex)
        for i in range(dimension):
            target = charge.copy()
            target[i] += 1
            mask = np.all(output_counts == target,axis=1)
            block[mask,:,i] = factor[i,:]/np.sqrt(np.sum(mask))
        blocks.append(block)
    for i in range(dimension):
        never_correct = output_counts[:,i] == 0
        masses = np.sum(abs(isometry[never_correct,:,i])**2,axis=1)
        wrong_probability = masses @ output_counts[never_correct,:]/count
        for symbol in range(dimension):
            if symbol == i:
                continue
            block = np.zeros((dimension**count,1,dimension),complex)
            word = symbol*sum(dimension**position for position in range(count))
            block[word,0,i] = np.sqrt(wrong_probability[symbol])
            blocks.append(block)
    return np.concatenate(blocks,axis=1)


def main():
    rng = np.random.default_rng(62117)
    checks = 0
    max_error = 0.
    for dimension,count in ((2,2),(2,3),(3,2),(3,3),(3,4),(4,2),(4,3)):
        environment_size = dimension+1
        for _ in range(8):
            shape = (dimension**count*environment_size,dimension)
            matrix = rng.standard_normal(shape)+1j*rng.standard_normal(shape)
            iso = np.linalg.qr(matrix,mode="reduced")[0].reshape(
                dimension**count,environment_size,dimension
            )
            factor = normalized_factor(iso,dimension)
            target = twirl_marginal(sum(marginal(dimension,count,factor,site)
                    for site in range(1,count+1))/count, dimension)
            symmetric = normalized_factor(reconstruct(iso,dimension,count),dimension)
            for site in range(1,count+1):
                projected = marginal(dimension,count,symmetric,site)
                error = np.max(abs(projected-target))
                max_error = max(max_error,error)
                assert error < 3e-14
                checks += 1
    print(f"{checks} torus-averaged raw Choi marginals reconstructed; "
          f"largest discrepancy {max_error:.2g}")


if __name__ == "__main__":
    main()
