"""Plot the two eight-site phase configurations as a vector figure."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from geometry import distances, polygon_and_center


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.85), layout="constrained")
    for ax, m, title, color in zip(
            axes, (8, 7), ("Regular octagon", "Heptagon and origin"),
            ("#19577c", "#a34711")):
        points = polygon_and_center(8, m)
        polygon = points[list(range(m)) + [0]]
        ax.plot(polygon[:, 0], polygon[:, 1], color=color, alpha=.45)
        ax.scatter(points[:, 0], points[:, 1], color=color, s=20)
        ax.axhline(0, color="#888888", linewidth=.6, alpha=.45)
        ax.axvline(0, color="#888888", linewidth=.6, alpha=.45)
        ax.set(xlim=(-1.25, 1.25), ylim=(-1.25, 1.25), aspect="equal",
               xticks=(-1, 0, 1), yticks=(-1, 0, 1),
               xlabel=f"Mean pair distance  {distances(points):.7f}",
               title=title)
    target = Path(__file__).resolve().parent/"paper"/"Eight-Site-Geometry.pdf"
    fig.savefig(target, metadata={"Author": "Edgar Uribe",
                                   "Title": "Eight-site distance comparison",
                                   "CreationDate": None})


if __name__ == "__main__":
    main()
