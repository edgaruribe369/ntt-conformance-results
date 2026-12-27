"""Build the theoretical odd-cycle regime comparison."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.6, 2.9), layout="constrained")
    contrast = np.linspace(0., 1., 401)
    limit = np.minimum(.5, contrast*pi*pi/8)
    n = 11.
    uniform_bound = n*n*(-np.expm1(.5*np.log1p(-contrast*np.sin(pi/(2*n))**2)))
    path_bound = 1/(1+np.sqrt(1-1/n**2))
    left.plot(contrast, limit, color="#165777", linewidth=2, label="Limit")
    left.plot(contrast, np.minimum(uniform_bound, path_bound),
              color="#a34711", linestyle="--", linewidth=1.1, label="11-site trial bound")
    left.axvline(4/pi**2, color="#767980", linestyle=":", linewidth=.9)
    left.set(xlabel=r"Branch parameter $\epsilon=4p(1-p)$", ylabel="Scaled deficit",
             ylim=(0., .57), title="Optimal large-cycle deficit")
    left.legend(frameon=False, loc="lower right")

    length = np.arange(3., 102., 2)
    threshold = 2/(np.sqrt(length**2-1)*np.sin(pi/np.sqrt(2*length))**2)
    right.plot(length, threshold, color="#165777", linewidth=1.6)
    right.scatter(length[:5], threshold[:5], color="#165777", s=12)
    right.axhline(4/pi**2, color="#767980", linestyle=":", linewidth=.9)
    right.set(xlabel="Odd cycle length", ylabel="Sufficient branch parameter",
              ylim=(.38, .82), title="Exact zero-bond regime")
    for ax in (left, right):
        ax.grid(axis="y", alpha=.2)
    target = Path(__file__).resolve().parent/"paper"/"Odd-Cycle-Regimes.pdf"
    fig.savefig(target, metadata={"Author": "Edgar Uribe", "Title": "Odd-cycle regimes",
                                   "CreationDate": None})


if __name__ == "__main__":
    main()
