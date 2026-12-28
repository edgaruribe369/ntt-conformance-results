"""Plot the critical Fisher fraction and three Poissonized comparisons."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests"))
from check_critical_fraction import limit_fraction, poissonized_fraction


def main():
    ratios = np.geomspace(.007, 100, 181)
    points = np.array([.25, 1., 4.])
    fractions = [limit_fraction(ratio) for ratio in ratios]
    finite = [poissonized_fraction(32, round(ratio * 32**2)) for ratio in points]
    fig, axis = plt.subplots(figsize=(6.3, 2.8), layout="constrained")
    axis.semilogx(ratios, fractions, color="#126870", lw=2.5, label="Critical limit")
    axis.axvline(1, color="#7e8792", ls="--", lw=1)
    axis.scatter(points, finite, facecolors="white", edgecolors="#202a3a", zorder=3,
                 label="Poissonized calculation at dimension 32")
    axis.set(xlabel=r"Copies per squared dimension $n/d^2$",
             ylabel="Retained Fisher fraction",
             ylim=(0, 1.02))
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(loc="lower right", frameon=False)
    axis.grid(alpha=.2, axis="y")
    fig.savefig(Path(__file__).with_name("critical-profile.pdf"),
                metadata={"Title": "Critical tomography profile", "Author": "Edgar Uribe"})


if __name__ == "__main__":
    main()
