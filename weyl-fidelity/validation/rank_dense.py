"""Independent matrix experiment for (Z/4)^2 and (Z/2)^3.

All local eigenspaces, bipartite measurement operators and conditional
density matrices are constructed explicitly. Python 3.10+ and NumPy.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from argparse import ArgumentParser
from itertools import product
from math import gcd, prod
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

TOL = 1e-9


def mul(a,b,d):
    """Polynomial product modulo t^m + t + 1, for m=2 or m=3."""
    m = len(a)
    c = [0]*(2*m-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    for j in range(2*m-2,m-1,-1):
        c[j-m] -= c[j]
        c[j-m+1] -= c[j]
    return tuple(x%d for x in c[:m])


def line_generators(d,m):
    """X coordinates in the monomial basis. Z coordinates are dual."""
    elems = list(product(range(d), repeat=m))
    mon = [tuple(int(i==j) for j in range(m)) for i in range(m)]
    def dual(z):
        return tuple(mul(x,z,d)[-1] for x in mon)
    assert len({dual(z) for z in elems})==len(elems)
    if m==2:
        assert all(dual((c,e))==(e,(c-e)%d) for c,e in elems)
    for slope in elems:
        yield [(x,dual(mul(x,slope,d)),d) for x in mon]
    for h in product(range(0,d,2), repeat=m):
        yield [(mul(h,z,d),dual(z),d) for z in mon]


def weyl(x,z,d):
    """Tensor product of X^a Z^b in lexicographic basis order."""
    W = np.ones((1,1),complex)
    for a,b in zip(x,z):
        local = np.diag(np.exp((2j*np.pi*b/d)*np.arange(d)))
        W = np.kron(W,np.roll(local,a,axis=0))
    return W


def joint(gens,d):
    """Multiply discrete Fourier spectral projectors of all generators."""
    periods = [s for x,z,s in gens]
    N = prod(periods)
    eye = np.eye(N)
    pieces = []
    ops = []
    for x,z,s in gens:
        U = weyl(x,z,d)
        assert all(np.linalg.norm(U@W-W@U)<TOL for W,_ in ops)
        end = np.linalg.matrix_power(U,s)
        half = 0 if np.linalg.norm(end-eye)<TOL else 0.5
        assert np.linalg.norm(end-(-1 if half else 1)*eye)<TOL
        roots = np.exp(2j*np.pi*(np.arange(s)+half)/s)
        powers = [np.linalg.matrix_power(U,k) for k in range(s)]
        pieces.append([sum(M/r**k for k,M in enumerate(powers))/s for r in roots])
        ops.append((U,roots))
    labels = np.array(list(product(*(range(s) for s in periods))))
    vectors = []
    for row in labels:
        P = eye
        for terms,index in zip(pieces,row):
            P = P @ terms[index]
        v = P[:,np.argmax(np.real(P.diagonal()))]
        v = v / np.linalg.norm(v)
        assert np.linalg.norm(P-np.outer(v,v.conj())) < TOL
        vectors.append(v)
    V = np.column_stack(vectors)
    assert np.linalg.norm(V.conj().T@V-eye) < TOL
    for i,(U,roots) in enumerate(ops):
        assert np.linalg.norm(U@V-V*roots[labels[:,i]])<TOL
    return V,labels


def bob_blocks(V,torsion,q,stabilizing):
    """Full conditional matrices without choosing a measurement for Bob.

    torsion contains normalized matrices for all order-two Bell errors.
    Test the bit preparation at both endpoints and one interior fidelity.
    """
    N = len(V)
    assert len(torsion)==q*q-1
    def conditional(A):
        data = (V.conj().T @ A).transpose(1,0,2)
        rho = (data.transpose(0,2,1)@data.conj())/len(A)
        assert np.max(abs(rho.trace(axis1=1,axis2=2)-1/N))<TOL
        return N*rho
    target = conditional(np.eye(N)[None,:,:]/np.sqrt(N))
    noise = conditional(torsion)
    expected_match = (stabilizing-1)/(q*q-1)
    assert np.max(abs(np.einsum("ijk,ikj->i",target,noise)-expected_match))<TOL
    alt = ((q+1)*noise-target)/q
    assert np.max(abs(alt.trace(axis1=1,axis2=2)-1))<TOL
    assert np.linalg.eigvalsh(alt).min()>-TOL
    # Independently predict the entire output, including the mixed
    # nonfree basis: noise is uniform on each reachable label except
    # that one identity must be removed from the unchanged class.
    same = V.conj().T[:,:,None]*V.T[:,None,:]
    transitions = (V.conj().T @ torsion @ V)*np.sqrt(N)
    counts = np.rint(np.sum(abs(transitions)**2,axis=0)).astype(int)
    assert np.all(counts.diagonal()==stabilizing-1)
    assert np.all(counts.sum(axis=1)==q*q-1)
    assert np.all((counts+np.eye(N,dtype=int))%stabilizing==0)
    expected_noise = np.einsum("ij,jkl->ikl",counts,same)/(q*q-1)
    errors = [np.linalg.norm(target-same),np.linalg.norm(noise-expected_noise)]
    for f in (0.,0.37,1.):
        pi = (1+q*f)/(q+1)
        errors.append(np.linalg.norm(f*target+(1-f)*noise-pi*target-(1-pi)*alt))
    return max(errors)


def study(d,m):
    assert (d,m) in ((4,2),(2,3))
    N,q = d**m,2**m
    elems = list(product(range(d),repeat=m))
    bell = []
    eigen = []
    torsion = []
    for x,z in product(elems,repeat=2):
        A = weyl(x,z,d)/np.sqrt(N)
        bell.append(A.ravel())
        order = d//gcd(d,*x,*z)
        if order==2:
            torsion.append(A)
        h = order**m
        if h==1:
            eigen.append((1,1,1))
        else:
            eigen.append((0,(q*(q+1)/h + q**3/h**4)/(q*q+q+1),q/(h*(q+1))))
    B = np.column_stack(bell)
    assert np.linalg.norm(B.conj().T@B-np.eye(N*N))<TOL
    torsion = np.array(torsion)
    lines = list(line_generators(d,m))
    assert len(lines) == N+N//q
    moments = np.zeros((3,N*N,N*N),complex)
    conditional_error = 0.
    for gens in lines:
        V,labels = joint(gens,d)
        # Outcomes (i,j) correspond to column i*N+j.
        pair = np.kron(V,V.conj())
        weights = []
        for i,j in product(labels.tolist(),repeat=2):
            delta = [a-b for a,b in zip(i,j)]
            order = d//gcd(d,*delta)
            S = 1 if order==1 else -q/(order**m)**2
            weights.append((S,S*S,int(order==1)))
        for k,score in enumerate(np.transpose(weights)):
            moments[k] += (pair*score)@pair.conj().T / len(lines)
        conditional_error = max(conditional_error,bob_blocks(V,torsion,q,q))
    err = [np.linalg.norm(M-(B*w)@B.conj().T) for M,w in zip(moments,np.transpose(eigen))]
    extra = []
    if (d,m)==(4,2):
        z = (0,0)
        e,h = (2,0),(0,2)
        extra = [
            ([(e,z,2),(h,z,2),(z,e,2),(z,h,2)],16),
            ([((1,0),z,4),(h,z,2),(z,h,2)],8),
        ]
    for gens,stabilizing in extra:
        V,_ = joint(gens,d)
        conditional_error = max(conditional_error,bob_blocks(V,torsion,q,stabilizing))
    assert max(err+[conditional_error])<TOL
    print("d",d,"m",m,"N",N,"q",q,"free bases",len(lines),"nonfree",len(extra),
          "Bell labels",N*N,"Bob blocks",N*(len(lines)+len(extra)),"passed")
    return err+[conditional_error]


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--residuals",action="store_true")
    args = parser.parse_args()
    for d,m in ((4,2),(2,3)):
        results = study(d,m)
        if args.residuals:
            print("Frobenius norms for mean, second, match and Bob:",*results)
