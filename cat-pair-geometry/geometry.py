"""Compare finite planar witnesses used in the small-branch expansion."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sqrt, tan

import numpy as np
from scipy.spatial.distance import pdist


def normalize(sample):
    sample = sample - np.mean(sample, axis=0)
    return sample / np.sqrt(np.mean(np.sum(sample*sample, axis=1)))


def fibonacci(n):
    idx = np.arange(n)
    heights = (2*idx+1)/n-1
    radii = np.sqrt(1-heights**2)
    angle = pi*(3-sqrt(5))*idx
    sample = radii[:, None]*np.column_stack([np.cos(angle), np.sin(angle)])
    return normalize(sample)


def polygon_and_center(n, m):
    """RMS-one configuration of the mth roots and n-m central points."""
    angles = 2*pi*np.arange(m)/m
    sample = np.vstack([np.column_stack([np.cos(angles), np.sin(angles)]),
                        np.zeros((n-m, 2))])
    return normalize(sample)


def ring_mean(n,m):
    return 2*sqrt(m/n)*(1/tan(pi/(2*m))+n-m)/(n-1)


def distances(sample):
    return np.mean(pdist(sample))


if __name__ == "__main__":
    print(" n  polygon        Fibonacci      best ring + center")
    for n in (4,5,6,7,8,9,10,12,16,24,32,50,100,200,500,1000):
        rp = distances(polygon_and_center(n,n))
        rf = distances(fibonacci(n))
        rc,m = max((ring_mean(n,m),m) for m in range(2,n+1))
        assert abs(rc-distances(polygon_and_center(n,m))) < 1e-12
        print(f"{n:4d}  {rp:.10f}   {rf:.10f}   {rc:.10f} (m={m})")
