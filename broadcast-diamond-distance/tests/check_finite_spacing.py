"""Compare the finite Hausdorff support spacing with all occupations."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi

import numpy as np


def partitions(total, size, minimum=1):
    if size == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total//size+1):
        for rest in partitions(total-first, size-1, first):
            yield first, *rest


def supports(dimension, receivers, slopes):
    counts = np.asarray(list(partitions(receivers+dimension-1, dimension)))
    roots = np.sqrt(counts)
    diag = np.eye(dimension)[None, :, :]*counts[:, None, :]
    rank_one = roots[:, :, None]*roots[:, None, :]
    matrices = (
        slopes[:, 0, None, None, None]*diag[None, :, :, :]
        + slopes[:, 1, None, None, None]*rank_one[None, :, :, :]/dimension
    )
    values = np.linalg.eigvalsh(matrices)[..., -1].max(axis=1)
    return np.maximum(values, 0)/receivers


def main():
    angles = np.linspace(0, 2*pi, 1440, endpoint=False)
    slopes = np.column_stack((np.cos(angles), np.sin(angles)))
    slopes = np.vstack(((0., 1.), slopes))
    tests = 0
    largest_excess = 0.
    for dimension in range(2, 9):
        critical = [2*(count+1-dimension)/(count-1) for count in range(2, 16)]
        critical = np.asarray([x for x in critical if x > 0])
        cusps = np.column_stack((critical, np.full(critical.shape, -dimension)))
        normals = np.vstack((slopes, cusps))
        coefficients = np.column_stack((normals.sum(axis=1), normals[:, 0],
                                        np.zeros(len(normals))))
        normals /= np.ptp(coefficients, axis=1)[:, None]
        previous = supports(dimension, 2, normals)
        for receivers in range(3, 16):
            current = supports(dimension, receivers, normals)
            bound = (dimension-1)/(dimension*receivers*(receivers-1))
            gap = previous-current
            assert abs(gap[0]-bound) < 5e-13
            excess = float(gap.max()-bound)
            assert excess < 5e-13, (dimension, receivers, excess)
            largest_excess = max(largest_excess, excess)
            tests += len(normals)
            previous = current
    print(f"{tests} full occupation support gaps checked; largest excess {largest_excess:.2g}")


if __name__ == "__main__":
    main()
