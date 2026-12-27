"""Draw theoretical first-order losses on the triangle and the five-cycle."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sin, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cycle import evaluate
from validate import triangle


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(6.75, 2.8), layout="constrained")
    a = np.linspace(.035, .53, 371)
    m = np.linspace(.012, .2, 320)
    specs = [
        (a, [1-triangle(x)[-1] for x in a],
         (1/(1+sqrt(3)), 1/(1+sqrt(2))),
         "Weighted triangle", "Probability of pair 12", "#20587a"),
        (m, [evaluate([x]+[(1-x)/4]*4)[1] for x in m],
         (1/17, sin(pi/8)/(4+sin(pi/8))),
         "Five-cycle with one smaller mass", "Smallest allocated mass", "#a84518"),
    ]
    for ax, (x, y, boundaries, title, xlabel, color) in zip(axes, specs):
        ax.plot(x, y, color=color, linewidth=2)
        for boundary in boundaries:
            ax.axvline(boundary, linestyle=":", linewidth=.85, color="#696b70")
        ax.set(xlabel=xlabel, title=title, ylim=(0, max(y)*1.1))
        ax.grid(axis="y", alpha=.22)
    axes[0].set_ylabel("First-order loss coefficient")
    axes[1].set_ylabel("First-order loss coefficient")
    target = Path(__file__).resolve().parent/"paper"/"Weighted-Response.pdf"
    fig.savefig(target, metadata={"Author": "Edgar Uribe", "Title": "Weighted pair response",
                                   "CreationDate": None})


if __name__ == "__main__":
    main()
