"""Full Gram dual for sector balance and direct physical Fourier witnesses."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np


def close(x,y):
    np.testing.assert_allclose(x, y, atol=1.e-10, rtol=0)


def require(ok):
    if not ok:
        raise ArithmeticError("Sector balance check failed")


def test(n):
    N = 2**n
    labels = np.arange(N).reshape((2,)*n)
    u = np.zeros(N)
    u[2**np.arange(n)] = 1/sqrt(n)
    phi = 2*pi*(n//2)/n
    gamma = -cos(phi)
    gain = ((n-2)*gamma+4*sin(phi))/n
    if n==5:
        upper = gain
        dy = sin(phi)
        dx = gamma+2*dy/(n-2)
        da = db = upper
    else:
        L = sqrt((n-2)**2+16)
        upper = L/n
        dy = 4/L
        dx = (n-2)/L+2*dy/(n-2)
        da, db = gamma, 2/(n-2)
    require(gain<=upper+1.e-12 and upper<1.)
    close(2*dy+(n-2)*dx, n*upper)
    require(2*da+(n-2)*db <= n*upper+1.e-12)
    r = np.array([0.,-1.,1.,0.])/sqrt(2)
    s = abs(r)
    both = np.eye(4)[-1]
    V = np.column_stack([r,both])
    U = np.column_stack([np.eye(4)[0],s])
    vac = np.eye(1,N//4).ravel()
    w = np.zeros(N//4)
    w[2**np.arange(n-2)] = 1/sqrt(n-2)
    E = np.zeros((N,4*n))
    total = np.zeros(N,complex)
    for i in range(n):
        ids = np.moveaxis(labels,(i,(i+1)%n),(0,1)).reshape(4,-1)
        E[ids.ravel(),4*i:4*i+4] = np.kron(V,np.column_stack([vac,w]))
        A = np.exp(1j*i*phi)*V@np.diag([1,1j])@U.T
        pair = A@u[ids]
        close(np.linalg.norm(pair),1.)
        x,y = r@pair@w, both@pair@vac
        close(abs(x)**2/(n-2),abs(y)**2/2)
        total[ids] += pair
    gram = E.T@E
    delta = np.diag(1+np.tile([da,dx,dy,db],n))-gram
    require(np.linalg.eigvalsh(delta)[0]>-1.e-10)
    close(np.linalg.norm(total)**2/n,1+gain)
    print(f"n={n}: nH(W_n)^2 between {1+gain:.10f} and {1+upper:.10f}")


if __name__ == "__main__":
    for n in range(5,12):
        test(n)
