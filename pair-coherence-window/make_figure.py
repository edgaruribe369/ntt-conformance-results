"""Plot the analytic crossover and radial cumulative mass."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from check_window import F, window


def main():
    base = pi*F
    figure, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
    parameter = np.linspace(0, 8, 161)
    value = [window(lam)[1]/sqrt(base) for lam in parameter]
    axes[0].plot(parameter, value, color="#14627a", lw=2)
    axes[0].set(xlabel=r"Scaled imbalance $\lambda$",
                ylabel=r"Normalized correction $V(\lambda)/V(0)$")
    radii = np.linspace(0, 1, 201)
    t = 1-np.sqrt(1-radii*radii)
    colors = ("#556176", "#2f8f88", "#19527b", "#ba6029")
    for lam, color in zip((0., .5, 2., 5.), colors):
        if lam == 0:
            mass = radii*radii
        else:
            nu, _ = window(lam)
            a = 2*lam
            denominator = nu+a*t
            mass = 2*base/a**2*((a+nu)*a*t/(nu*denominator)-np.log1p(a*t/nu))
        axes[1].plot(radii, mass, color=color, lw=1.6,
                     label=fr"$\lambda={lam:g}$")
    axes[1].set(xlabel=r"Packing center radius $R$",
                ylabel="Fraction of centers inside $R$", xlim=(0, 1), ylim=(0, 1.02))
    axes[1].legend(loc="lower right", fontsize=8, frameon=False)
    for ax in axes:
        ax.grid(alpha=.18)
        ax.spines[["top", "right"]].set_visible(False)
    path = Path(__file__).resolve().parent/"paper"/"window-figure.pdf"
    figure.savefig(path, metadata={"CreationDate": None, "ModDate": None})


if __name__ == "__main__":
    main()

