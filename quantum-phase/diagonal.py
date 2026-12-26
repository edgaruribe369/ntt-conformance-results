"""Local Gram, threshold and constructive diagonal bounds on the W ring."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np

RNG = np.random.default_rng(652)
TOL = 2.e-9


def require(ok):
    if not ok:
        raise ArithmeticError("Diagonal reduction test failed")


def direct(U):
    """Build the full state and return n times the sum of adjacent overlaps."""
    n = len(U)
    N = 2**n
    labels = np.arange(N).reshape((2,)*n)
    u = np.zeros(N)
    u[2**np.arange(n)] = 1/sqrt(n)
    r = np.array([0.,-1.,1.,0.])/sqrt(2)
    P = np.column_stack([np.eye(4)[0],abs(r)])
    Q = np.column_stack([r,np.eye(4)[-1]])
    total = np.zeros(N,complex)
    for j in range(n):
        ids = np.moveaxis(labels,(j,(j+1)%n),(0,1)).reshape(4,-1)
        total[ids] += Q@U[j]@P.T@u[ids]
    return n*(np.linalg.norm(total)**2-n)


def S(x):
    return np.roll(x,-1,axis=-1)


def R(x):
    return np.roll(x,1,axis=-1)


def objective(U):
    x,z,y,t = U.reshape(len(U),4).T
    return (-(len(U)-2)*np.vdot(x,S(x))+2*np.vdot(t,S(x)-R(x))
            +2*np.vdot(y,S(y))-2*np.vdot(z,S(z))).real


def diagonal(x):
    U = np.zeros((len(x),2,2),complex)
    U[:,0,0] = x
    U[:,1,1] = np.exp(1j*np.angle(S(x)-R(x)))
    return U


def verify(n,j):
    k = n-2
    L = sqrt(k*k+16)
    h = k+4-L
    step = (pi if n%2 else 2*pi)/n
    mode = (-np.exp(1j*step))**np.arange(n)
    trial = n*(k*cos(step)+4*sin(step))
    require(abs(objective(diagonal(mode))-trial) < TOL)
    param = j%8
    if param==0:
        b = np.zeros(n)
    elif param==1:
        b = np.ones(n)
    elif param==2:
        b = RNG.integers(0,2,n).astype(float)
    elif param==3:
        b = 1.e-4*RNG.random(n)
    elif param==4:
        b = np.eye(n)[j%n]
    elif param==5:
        b = np.full(n,RNG.random())
    else:
        b = RNG.random(n)
    a = np.sqrt(1-b*b)
    xi,tau,chi = np.exp(2j*pi*RNG.random((3,n)))
    if j%3==0:
        xi = mode
    if j%4==0:
        tau = np.exp(1j*np.angle(S(xi)-R(xi)))
    U = np.array([[a*xi,-b*xi*tau*chi.conj()],[b*chi,a*tau]]).transpose(2,0,1)
    require(np.linalg.norm(U.conj().transpose(0,2,1)@U-np.eye(2))<TOL)
    actual = objective(U)
    if n<=11 and j<16:
        require(abs(actual-direct(U))<TOL)
        require(abs(objective(diagonal(xi))-direct(diagonal(xi)))<TOL)

    phase = -S(xi)*xi.conj()

    def G(w):
        return (k*(w*phase.real).sum(axis=-1)
                +2*abs(w*phase-R(w*phase).conj()).sum(axis=-1))

    w = a*S(a)
    M = b@b
    T = ((a-S(a))**2).sum()/2
    B = ((b-S(b))**2).sum()/2
    val = G(np.ones(n))
    require(abs(val-objective(diagonal(xi)))<TOL)
    # This explicit candidate can replace the unknown optimum in the proof.
    candidate = max(trial,val)
    g = n*L-candidate
    require(-TOL<=g<(1.5 if n==6 else 3.))
    edges = np.sort(np.r_[0,w,1])
    weights = np.diff(edges)
    masks = (w[None,:]>=((edges[1:]+edges[:-1])/2)[:,None]).astype(float)
    require(np.linalg.norm(weights@masks-w)<TOL)
    V = abs(w-R(w)).sum()/2
    require(actual<=G(w)+4*b@S(b)+TOL)
    require(G(w)<=weights@G(masks)+TOL)
    require(weights@G(masks)<=L*w.sum()+h*V-g*w.min()+TOL)
    require(V<=T+sqrt(2*M*B)+TOL)
    require(1-w.min()<=M/2+T+TOL)
    slack = (L-4-h*h/8-g/2)*M+(L-h-g)*T
    if n==5:
        gamma = cos(pi/5)
        require(g<9/8)
        require(actual<=G(w)+2*(M-B)+2*gamma*M+TOL)
        require(V<=T+M/2+TOL)
        slack = (5-2-2*gamma-.75-g/2)*M+(3-g)*T
    require(actual+slack<=candidate+TOL)
    require(slack+TOL>=M/20)


if __name__ == "__main__":
    for n in list(range(5,20))+[24,50,99,100]:
        for j in range(64):
            verify(n,j)
    print("1216 unitary tuples passed threshold and constructive diagonal checks")
    print("224 direct tensor checks passed on rings of lengths 5 to 11")
