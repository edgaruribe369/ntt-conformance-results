"""Independent matrix check of locally twirled joint graph-basis tests."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np

WEIGHTS = [(1,1), (1,0,3), (1,0,3,4), (1,0,2,8,5),
           (1,0,0,10,15,6), (1,0,0,0,45,0,18)]
CYCLE = [(i,(i+1)%5) for i in range(5)]
EDGES = [[], [(0,1)], [(0,1),(0,2)], [(0,1),(1,2),(2,3)],
         CYCLE, CYCLE+[(5,i) for i in range(5)]]
PHI = np.eye(2).ravel()/np.sqrt(2)
P = np.outer(PHI,PHI)
TOL = 1e-11


def twirl(rho):
    # Average the state of each pair independently over twelve local choices.
    I = np.eye(2)
    X = I[::-1]
    Y = np.array([[0,-1j],[1j,0]])
    Z = np.diag([1,-1])
    C = (I-1j*(X+Y+Z))/2
    out = np.zeros((4,4),complex)
    for pauli in (I,X,Y,Z):
        for rotate in (I,C,C@C):
            u = rotate@pauli
            v = np.kron(u,u.conj())
            out += v@rho@v.conj().T
    return out/12


def accepted_columns(n,edges):
    # Graph basis vectors V[:,s] = CZ_edges H^n |s>.
    d = 2**n
    x = (np.arange(d)[:,None] >> np.arange(n)) & 1
    phase = x@x.T
    for i,j in edges:
        phase += (x[:,i]*x[:,j])[:,None]
    V = (-1.)**phase/np.sqrt(d)
    assert np.linalg.norm(V.T@V-np.eye(d)) < TOL
    # Each column is |v_s> tensor |conj(v_s)>, reordered into n adjacent pairs.
    cols = (V[:,None,:]*V[None,:,:].conj()).reshape((2,)*(2*n)+(d,))
    axes = [k for j in range(n) for k in (j,n+j)] + [2*n]
    return cols.transpose(axes).reshape((4,)*n+(d,))


def probability(rho,cols):
    # Contract Tr(projector rho^n) without storing a 4096 x 4096 array.
    w = cols
    for j in range(cols.ndim-1):
        w = np.moveaxis(np.tensordot(rho,w,axes=(1,j)),0,j)
    value = np.vdot(cols,w)
    assert abs(value.imag)<TOL
    return value.real


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    orth = np.array([1,1+2j,2-1j,-1])
    orth /= np.linalg.norm(orth)
    assert abs(PHI@orth)<TOL
    for n,(edges,A) in enumerate(zip(EDGES,WEIGHTS),1):
        cols = accepted_columns(n,edges)
        worst = control = 0.
        for F in (0.,.25,.27,.81,.99,1.):
            iso = F*P+(1-F)*(np.eye(4)-P)/3
            psi = np.sqrt(F)*PHI+np.sqrt(1-F)*orth
            raw = np.outer(psi,psi.conj())
            avg = twirl(raw)
            assert abs(PHI@raw@PHI-F)<TOL and np.linalg.norm(avg-iso)<TOL
            expected = sum(a*F**(n-j)*((1-F)/3)**j for j,a in enumerate(A))
            for state in (iso,avg):
                worst = max(worst,abs(probability(state,cols)-expected))
            control = max(control,abs(probability(raw,cols)-expected))
        assert worst<TOL and control>1e-4
        print(f"n={n} max error {worst:.3g} max untwirled deviation {control:.6g}")


if __name__=="__main__":
    main()
