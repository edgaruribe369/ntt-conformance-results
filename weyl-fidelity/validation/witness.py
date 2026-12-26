"""Independent four-level matrix test for the separation witness.

The script uses exact finite ensembles and pure Bell amplitudes with NumPy
floating-point matrix arithmetic. It checks Bob's entire conditional blocks.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import argparse
from itertools import product
import numpy as np

TOL = 1e-10


def proj(v):
    return np.outer(v,v.conj())


def weyl(d,x,z):
    return np.roll(np.diag(np.exp(2j*np.pi*z*np.arange(d)/d)),x,axis=0)


def ququart_bases():
    for x,z in ((1,0),(1,1),(1,2),(1,3),(0,1),(2,1)):
        W = weyl(4,x,z)
        values,V = np.linalg.eig(W)
        off = (x*z%2)/2
        idx = np.rint(np.angle(values)*2/np.pi-off).astype(int) % 4
        assert set(idx)==set(range(4))
        V = V[:,np.argsort(idx)]
        assert np.linalg.norm(W@V-V*np.exp((2j*np.pi/4)*(np.arange(4)+off))) < TOL
        yield (x,z),{(k*x%4,k*z%4) for k in range(4)},V
    # One extra noncyclic basis, diagonalizing X^2 and Z^2 together.
    A,B = weyl(4,2,0),weyl(4,0,2)
    _,V = np.linalg.eigh(A+2*B)
    for W in (A,B):
        assert np.linalg.norm(abs(V.conj().T@W@V)-np.eye(4)) < TOL
    yield None,set(product((0,2),repeat=2)),V


def ensemble():
    # 4 computational pairs and all 3^4 phase choices, with global
    # phase repetitions retained as in the finite construction.
    comp = sum(proj(np.kron(v,v)) for v in np.eye(4))/4
    phase = np.zeros((16,16),complex)
    for k in product(range(3),repeat=4):
        v = np.exp(2j*np.pi*np.array(k)/3)/2
        phase += proj(np.kron(v,v.conj()))/81
    return (comp+4*phase)/5


def conditional(rho,V):
    # Column i of V is Alice's local vector. Contract the two Alice
    # tensor axes, then divide by the probability of each outcome.
    blocks = np.einsum("ai,abcd,ci->ibd",V.conj(),rho.reshape(4,4,4,4),V)
    probabilities = blocks.trace(axis1=1,axis2=2)
    assert np.max(abs(probabilities-0.25)) < TOL
    return blocks/probabilities[:,None,None]


def histogram(rho,V):
    U = np.kron(V,V.conj())
    probs = (U.conj().T@rho@U).diagonal().real.reshape(4,4)
    return np.array([np.trace(np.roll(probs,i,axis=0)) for i in range(4)])


def minimum_pt(rho):
    pt = rho.reshape(4,4,4,4).transpose(0,3,2,1).reshape(16,16)
    return np.linalg.eigvalsh(pt).min()


def witnesses():
    phi = np.eye(4).ravel()/2
    sigma = ensemble()
    assert np.linalg.norm(sigma-(np.eye(16)+4*proj(phi))/20) < TOL
    assert abs(phi@sigma@phi-0.25)<TOL and minimum_pt(sigma)>-TOL
    bell = {(x,z):proj(weyl(4,x,z).ravel()/2) for x,z in product(range(4),repeat=2)}
    bases = list(ququart_bases())
    assert all(np.linalg.norm(V.conj().T@V-np.eye(4))<TOL for _,_,V in bases)
    hidden,seen,worst = 0,0,0.
    for a,b in bell:
        if (a,b)==(0,0):
            continue
        tau = sigma + sum(P*np.cos(np.pi*(a*z-b*x)/2)/20
                          for (x,z),P in bell.items())
        assert np.linalg.norm(tau-tau.conj().T)<TOL
        assert abs(np.trace(tau)-1)<TOL and np.linalg.eigvalsh(tau).min()>-TOL
        assert abs(phi@tau@phi-0.30)<TOL and minimum_pt(tau)<-TOL
        for _,L,V in bases:
            distance = np.linalg.norm(conditional(tau,V)-conditional(sigma,V))
            if (a,b) not in L:
                assert distance < TOL
                worst = max(worst,distance)
                hidden += 1
            else:
                assert distance > TOL
                seen += 1
    # The separate maximum-width example, a different pair of states.
    A,B = (sum(bell[x,z] for x in range(4))/4 for z in (0,2))
    for label,_,V in bases:
        dist = np.linalg.norm(conditional(A,V)-conditional(B,V))
        assert (dist>TOL)==(label==(1,0))
        if label is not None:
            expected = np.ones(4)/4 if label[1]%2 else np.array([.5,0,.5,0])
            if label==(1,0):
                assert np.linalg.norm(histogram(A,V)-[1,0,0,0])<TOL
                assert np.linalg.norm(histogram(B,V)-[0,0,1,0])<TOL
            else:
                for rho in (A,B):
                    assert np.linalg.norm(histogram(rho,V)-expected)<TOL
    print("15 witness frequencies, 7 bases,",hidden,"invisible and",seen,"visible pairs passed")
    return worst


def unrestricted():
    total = 0
    for d in range(4,37):
        p = next(i for i in range(2,d+1) if d%i==0)
        if p==d:
            continue
        j = np.arange(p)
        V = np.kron(np.eye(d//p),np.exp((2j*np.pi/p)*np.outer(j,j))/np.sqrt(p))
        assert np.linalg.norm(V.conj().T@V-np.eye(d))<TOL
        for x,z in product(range(0,d,d//p),repeat=2):
            W = weyl(d,x,z)
            amp = (np.kron(V,V.conj()).conj().T@W.ravel()/np.sqrt(d)
                   if d==4 else (V.conj().T@W@V/np.sqrt(d)).ravel())
            prob = np.sum(abs(amp.reshape(d,d).diagonal())**2)
            assert abs(prob-int(x==z==0))<TOL
        total += 1
    print(total,"composite dimensions passed block Fourier agreement test")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--residuals",action="store_true")
    args=parser.parse_args()
    err=witnesses()
    unrestricted()
    if args.residuals:
        print("maximum hidden conditional Frobenius residual",err)
