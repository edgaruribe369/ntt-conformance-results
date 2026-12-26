"""Independent Hilbert-space check using actual local eigenvectors.

Run with Python 3.10+ and NumPy. No network or hardware backend.
Outputs counts only by default. Use --residuals to print floating errors.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

import argparse
from collections import Counter
from fractions import Fraction as F
from math import gcd
import os
# Small local diagonalizations are typically faster with one BLAS thread.
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


DEFAULT = (*range(2, 17), 18, 20, 24, 25, 27, 30, 32)
TOLERANCE = 1e-9


def factors(d):
    """Yield (prime, full prime power)."""
    p = 2
    while p*p <= d:
        q = 1
        while d % p == 0:
            d //= p
            q *= p
        if q > 1:
            yield p, q
        p += 1
    if d > 1:
        yield d, d


def generators(d):
    """One generator of each free cyclic module, by direct orbit removal."""
    units = [v for v in range(d) if gcd(v, d) == 1]
    left = {(a,b) for a in range(d) for b in range(d) if gcd(a,b,d) == 1}
    while left:
        a, b = min(left)
        orbit = {(a*v % d,b*v % d) for v in units}
        assert len(orbit) == len(units) and orbit <= left
        left.difference_update(orbit)
        yield a, b


def score(parts, delta):
    y = F(1)
    for p, q in parts:
        h = q // gcd(q,delta)
        if h > 1:
            y *= F(-p,h*h)
    return y


def eigenvectors(d,a,b):
    """Columns ordered by the spectral label for X^a Z^b.

    The d-th power is (-1)^(ab(d-1)) I. The half-step for even
    dimensions is essential when both exponents are odd.
    """
    j = np.arange(d)
    U = np.roll(np.diag(np.exp((2j*np.pi*b/d)*j)),a,axis=0)
    values, V = np.linalg.eig(U)
    shift = ((a*b*(d-1)) % 2) / 2
    labels = np.rint(np.angle(values)*d/(2*np.pi) - shift).astype(int) % d
    assert np.array_equal(np.sort(labels), j)
    V = V[:, np.argsort(labels)]
    target = np.exp((2j*np.pi/d)*(j+shift))
    assert np.linalg.norm(U@V - V*target) < TOLERANCE
    assert np.linalg.norm(V.conj().T@V - np.eye(d)) < TOLERANCE
    return V


def from_measurements(d, parts, choices):
    """Build E[S], E[S^2] and the equal-label event, no Bell assumption."""
    j = np.arange(d)
    s = np.array([float(score(parts, t)) for t in j])
    weights = s[(j[:,None]-j[None,:]) % d]
    operators = np.zeros((3,d*d,d*d),dtype=complex)
    for a,b in choices:
        V = eigenvectors(d,a,b)
        # P[(u,v),i] = <u|i><i|v>. Bob uses the conjugate projectors.
        P = (V[:,None,:]*V[None,:,:].conj()).reshape(d*d,d)
        for t,W in enumerate((weights,weights**2,np.eye(d))):
            # Contract the two local settings, then arrange bipartite indices.
            M = ((P@W)@P.conj().T).reshape(d,d,d,d)
            operators[t] += M.transpose(0,2,1,3).reshape(d*d,d*d)
    return operators / len(choices)


def predictions(parts,x,z):
    """Return conjectured second moment and match probability for vec(X^x Z^z)."""
    second = match = F(1)
    for p,q in parts:
        h = q // gcd(q,x,z)
        if h > 1:
            second *= (F(p*(p+1),h) + F(p**3,h**4)) / (p*p+p+1)
            match *= F(p,h*(p+1))
    return second,match


def predicted_operators(d,parts):
    """Form both operators as explicit sums of Bell projectors."""
    j = np.arange(d)
    U = np.exp(2j*np.pi*np.outer(j,j)/d) / np.sqrt(d)
    expected = np.zeros((2,d*d,d*d),dtype=complex)
    spectra = [Counter(),Counter()]
    for x in range(d):
        # vec(X^x Z^z) has support only on these d joint indices.
        rows = ((j+x) % d)*d+j
        for k,vals in enumerate(zip(*(predictions(parts,x,z) for z in j.tolist()))):
            spectra[k].update(vals)
            expected[k][np.ix_(rows,rows)] = (U*np.array(vals,float))@U.conj().T
    return expected,spectra


def check(d):
    if d < 2:
        raise ValueError("dimension must be at least two")
    parts = list(factors(d))
    choices = list(generators(d))
    count = 1
    for p,q in parts:
        count *= q+q//p
    assert len(choices) == count
    moments = from_measurements(d,parts,choices)
    phi = np.eye(d).ravel()/np.sqrt(d)
    expected,spectra = predicted_operators(d,parts)
    residuals = [np.linalg.norm(moments[0] - np.outer(phi,phi))]
    for B,E,counts in zip(moments[1:],expected,spectra):
        residuals.append(np.linalg.norm(B-E))
        assert counts[F(1)] == 1
        values = np.array(sorted(counts.elements()),float)
        assert np.max(np.abs(np.linalg.eigvalsh(B)-values)) < TOLERANCE
    assert max(residuals) < TOLERANCE
    p = parts[0][0]
    assert max(v for v in spectra[0] if v<1) == F(1,p)
    assert max(v for v in spectra[1] if v<1) == F(1,p+1)
    return count,residuals


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions",type=int,nargs="*")
    parser.add_argument("--residuals",action="store_true")
    args = parser.parse_args()
    dimensions = args.dimensions or DEFAULT
    summary = []
    for d in dimensions:
        count,residuals = check(d)
        summary.append((count,max(residuals)))
        if args.residuals:
            print(d,count,*(f"{r:.3g}" for r in residuals))
    print(len(dimensions),"dimensions,",sum(c for c,_ in summary),"local bases,",
          sum(d*d for d in dimensions),"Bell labels passed")
    if args.residuals:
        print("max Frobenius residual",max(r for _,r in summary))


if __name__ == "__main__":
    main()
