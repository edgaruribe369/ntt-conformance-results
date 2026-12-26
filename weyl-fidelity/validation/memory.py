"""Full Bob states after Alice's rank-one measurement on each IID copy.

This check uses dense.py for actual shifted-phase eigensystems only.
It does not measure Bob or discard the off-diagonal entries of his state.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from dense import DEFAULT, eigenvectors
import argparse
from math import gcd
import numpy as np


def torsion_amplitudes(d,p):
    """Matrices of normalized bipartite amplitudes, target first."""
    j = np.arange(d)
    mats = []
    for x in range(0,d,d//p):
        for z in range(0,d,d//p):
            plane = np.diag(np.exp(2j*np.pi*z*j/d)/np.sqrt(d))
            mats.append(np.roll(plane,x,axis=0))
    return np.array(mats)


def condition(V,amplitudes):
    # Contract Alice's index with each bra. Rows of each term are
    # unnormalized conditional Bob wavefunctions for Alice labels i.
    b = (V.conj().T @ amplitudes).transpose(1,0,2)
    return (b.transpose(0,2,1) @ b.conj()) / len(amplitudes)


def check(d,p):
    """Check every generator, including all unit powers of a basis."""
    amplitudes = torsion_amplitudes(d,p)
    generators = 0
    worst = 0.0
    for a in range(d):
        for b in range(d):
            if gcd(a,b,d) != 1:
                continue
            V = eigenvectors(d,a,b)
            clean = condition(V,amplitudes[:1])
            noisy = condition(V,amplitudes[1:])
            # The full blocks have trace 1/d, including Alice's probability.
            for blocks in (clean,noisy):
                assert np.max(np.abs(blocks.trace(axis1=1,axis2=2)-1/d)) < 1e-11
            # F-independent preparation conditional on an unchanged or
            # changed label. Every nonzero shift of additive order p counts.
            vectors = V.conj().T
            same = vectors[:,:,None]*vectors.conj()[:,None,:]
            shifted = sum(np.roll(same,k*d//p,axis=0) for k in range(1,p))/(p-1)
            # Equality at both endpoints implies equality by affinity for all F.
            # One interior value additionally exercises the mixture convention.
            for f in (0.,1.,0.37):
                pi = (1+p*f)/(p+1)
                actual = d*(f*clean + (1-f)*noisy)
                residual = actual - (pi*same+(1-pi)*shifted)
                worst = max(worst,float(np.linalg.norm(residual,axis=(1,2)).max()))
            generators += 1
    assert worst < 1e-9
    return generators,worst


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions",type=int,nargs="*")
    parser.add_argument("--residuals",action="store_true")
    args = parser.parse_args()
    dimensions = args.dimensions or DEFAULT
    generators = blocks = 0
    maximum = 0.
    for d in dimensions:
        if d<2:
            parser.error("dimension must be at least two")
        p = next(t for t in range(2,d+1) if d%t==0)
        size,error = check(d,p)
        generators += size
        blocks += size*d
        maximum = max(maximum,error)
        if args.residuals:
            print(d,p,size,error)
    print(len(dimensions),"dimensions,",generators,"primitive generators,",
          blocks,"conditional Bob labels passed")
    if args.residuals:
        print("maximum conditional Frobenius residual",maximum)
