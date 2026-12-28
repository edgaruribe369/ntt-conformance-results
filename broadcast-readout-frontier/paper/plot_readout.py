"""Generate the qutrit tradeoff plot from its reducing planes."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    dimension, rank, survival = 3, 2, .8
    alpha = survival * rank
    beta = (1 - survival) * dimension / rank
    t = (dimension - 2) / (dimension - 1)
    a_vector = np.array([0, alpha / 2])
    z_vector = np.array([beta * np.sqrt(t * (1 - t)), (beta * (2 * t - 1) - alpha) / 2])
    limits = np.array([.64, 2.74])
    vectors = np.array([a_vector, z_vector])
    penalties = []
    weights = np.concatenate(([0], np.geomspace(1e-4, 1e4, 801), [np.inf]))
    population = np.outer(a_vector, a_vector)
    coherence = np.outer(z_vector, z_vector)
    for weight in weights:
        score = population if np.isinf(weight) else weight * population + coherence
        axis = np.linalg.eigh(score)[1][:, -1]
        block_losses = np.sum(vectors**2, axis=1) - (vectors @ axis)**2
        penalties.append(100 * (2 / dimension) * block_losses / limits)
    losses = np.array(penalties)
    fig, ax = plt.subplots(figsize=(6.2, 2.9), layout="constrained")
    ax.plot(*losses.T, color="#126870", lw=2.6, label="Optimal block readout")
    ax.plot(*losses[[0, -1]].T, color="#586479", lw=1.5, linestyle="--",
            label="Randomize between endpoint readouts")
    ax.scatter(*losses[[0, -1]].T, color="#126870", s=19, zorder=4)
    ax.set(xlabel="Population information lost (%)",
           ylabel="Coherence information lost (%)")
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.grid(alpha=.18)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(Path(__file__).with_name("qutrit-frontier.pdf"),
                metadata={"Title": "Qutrit readout tradeoff", "Author": "Edgar Uribe"})


if __name__ == "__main__":
    main()
