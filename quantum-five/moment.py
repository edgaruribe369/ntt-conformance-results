"""Numerical primal and dual checks with a mean outside-vacuum constraint."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np


def close(x,y):
    np.testing.assert_allclose(x, y, atol=1.e-10, rtol=0)


def require(ok):
    if not ok:
        raise ArithmeticError("Vacuum moment check failed")


def test(n):
    phi = 2*pi*(n//2)/n
    gamma = -cos(phi)
    h = sqrt(2/(n-2))*sin(phi)
    p = gamma+h*h/gamma
    N = 2**n
    labels = np.arange(N).reshape((2,)*n)
    u = np.zeros(N)
    u[2**np.arange(n)] = 1/sqrt(n)
    full = np.zeros((N,4*n),complex)
    coef = np.empty(4*n,complex)
    r = np.array([0.,-1.,1.,0.])/sqrt(2)
    both = np.eye(4)[-1]
    vac = np.zeros(N//4)
    vac[0] = 1.
    w = np.zeros(N//4)
    w[2**np.arange(n-2)] = 1/sqrt(n-2)
    # Outside vacuum for the first two columns, one excitation for the rest.
    block = np.kron(np.stack([vac,w]),np.stack([r,both])).reshape(4,-1,4)
    block = block.transpose(2,1,0).reshape(N,4)
    for i in range(n):
        ids = np.moveaxis(labels,(i,(i+1)%n),(0,1)).reshape(4,-1)
        sl = slice(4*i,4*i+4)
        full[ids.ravel(),sl] = block
        phase = np.exp(1j*i*phi)
        x = phase*sqrt((n-2)/n)
        y = 1j*h*x/gamma
        coef[sl] = [phase*sqrt(2/n-abs(y)**2),y,x,0.]
        state = (full[:,sl]@coef[sl])[ids]
        close(np.linalg.norm(state),1.)
        close(np.linalg.norm(state[:,0])**2,2/n)
        # A single off-diagonal entry in the outside Schmidt basis differs.
        close(np.vdot(u[ids]@vac,u[ids]@w),0.)
        require(abs(np.vdot(state@vac,state@w)) > .01)

    # The diagonal bound on the full edge Gram matrix needs no Fourier basis.
    gram = full.conj().T@full
    diff = np.diag(1+np.tile([gamma,gamma,p,p],n))-gram
    close(np.linalg.eigvalsh(diff)[0],0.)
    close(diff@coef,np.zeros(4*n))
    score = np.linalg.norm(full@coef)/n
    close(n*score**2,1+gamma+2*(1-gamma**2)/(n*gamma))
    if n==5:
        physical = sqrt((1+(3*gamma+4*sin(pi/5))/5)/5)
        require(physical < score < sqrt(2/5))
    print(f"n={n}: diagonal dual and explicit witness agree, T_n={score:.10f}")


if __name__ == "__main__":
    for n in range(5,12):
        test(n)
