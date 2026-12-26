"""Generate the vector comparison of the exact uniform single-loss curves."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np


def mean_coherence(n, p):
    first = np.sqrt((n-1)*(1+p)/n)
    middle = np.sqrt((1-p)*(n-2)/n) + np.sqrt(2*p/n)
    return np.where(p <= 1/(2*n-3), first, np.where(p <= 2/n, middle, 1))


def main():
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    fig, panels = plt.subplots(1, 2, sharey=True, figsize=(6.5, 2.55),
                               layout="constrained")
    p = np.linspace(0, .5, 501)
    for ax, n, ink in zip(panels, (4, 8), ("#125276", "#9b440f")):
        ax.plot(p, mean_coherence(n, p), color=ink, linewidth=2)
        ax.axhline(np.sqrt((n-1)/n), color="#62656b", linestyle="--", linewidth=.9)
        for boundary in (1/(2*n-3), 2/n):
            ax.axvline(boundary, color="#62656b", linestyle=":", linewidth=.9)
            ax.plot(boundary, mean_coherence(n, boundary), marker="o",
                    color=ink, markersize=3.8)
        ax.set(xlim=(0, .507), ylim=(.85, 1.009), title=f"{n} sites",
               xlabel="Smaller branch probability $p$")
        ax.set_xticks([0,.1,.2,.3,.4,.5])
        ax.yaxis.set_major_locator(MultipleLocator(.04))
        ax.grid(axis="y", alpha=.22)
    panels[0].set_ylabel("Mean recovered amplitude")
    target = Path(__file__).resolve().parent / "paper" / "Uniform-Cat-Curves.pdf"
    fig.savefig(target, metadata={"Title": "Uniform single-site erasure curves",
                                   "Author": "Edgar Uribe", "CreationDate": None})


if __name__ == "__main__":
    main()
