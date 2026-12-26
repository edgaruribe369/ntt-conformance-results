"""Independent LP and Bell-probe checks of the finite Weyl bounds.

Run with Python 3.10+, NumPy and SciPy. Generates no hardware data.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations, product
from math import sqrt
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import eye, hstack, kron, vstack, csr_matrix

TOL = 2e-8


def check(ok):
    if not ok:
        raise ArithmeticError("numerical check failed")


def norm(p, rows, q):
    return np.abs(p[:, None]*rows-q[:, None]/rows.shape[1]).sum()/2


def solve(p, rows, epsilon):
    """Minimize half the absolute error with an explicit TV constraint."""
    n, K = rows.shape
    check(np.min(p) >= 0 and abs(p.sum()-1) < TOL and np.min(rows) > -TOL)
    check(np.max(np.abs(rows.sum(axis=1)-1)) < TOL)
    # Variables: q (n), absolute flag deviations (n), cell errors (nK).
    B = kron(eye(n),np.ones((K,1))/K)
    I = eye(n)
    Z = csr_matrix((n*K,n))
    x = (p[:,None]*rows).ravel()
    A = vstack([hstack([ I,-I,Z.T]),hstack([-I,-I,Z.T]),
                hstack([ B, Z,-eye(n*K)]),hstack([-B,Z,-eye(n*K)]),
                csr_matrix(np.r_[np.zeros(n),np.ones(n),np.zeros(n*K)])])
    rhs = np.r_[p,-p,x,-x,2*epsilon]
    c = np.r_[np.zeros(2*n),np.full(n*K,.5)]
    eq = np.r_[np.ones(n),np.zeros(n+n*K)]
    res = linprog(c,A,rhs,eq[None,:],[1.],method="highs",
                  options=dict(primal_feasibility_tolerance=1e-10,
                               dual_feasibility_tolerance=1e-10))
    check(res.success)
    q = res.x[:n]
    check(abs(q.sum()-1)<TOL and np.abs(q-p).sum()/2 < epsilon+TOL)
    check(abs(norm(p,rows,q)-res.fun)<TOL)
    return norm(p,rows,p)-res.fun, q


def bell_basis(d):
    """Orthonormal vectors from applying each X^a Z^b to half a Bell pair."""
    om = np.exp(2j*np.pi/d)
    basis = np.column_stack([
        (np.roll(np.eye(d),a,axis=0) @ np.diag(om**(b*np.arange(d)))).ravel()
        for a,b in product(range(d),repeat=2)])/sqrt(d)
    check(np.max(np.abs(basis.conj().T @ basis-np.eye(d*d)))<TOL)
    return basis


def bell(p,rows,q,basis):
    total = 0
    K = len(basis)
    for mass,lam,sim in zip(p,rows,q):
        diff = mass * (basis*lam) @ basis.conj().T-sim*np.eye(K)/K
        total += np.abs(np.linalg.eigvalsh(diff)).sum()
    check(abs(total/2-norm(p,rows,q))<TOL)


def uniform(K, ell):
    return (np.arange(K)<ell).astype(float)/ell


def envelope(K,eps):
    # Evaluate the upper hull directly at all grid knots in the budget.
    t = np.arange(K)/K
    H = t*(1-1/K-t)
    return max(np.interp(eps,t,H),H[t<=eps].max())


def extremizer(K,eps):
    e = min(eps,((K-1)//2)/K)
    j = int(np.floor(K*e))
    if j == 0:
        p, lengths = [e,1-e],[1,K-1]
    else:
        alpha = K*e-j
        lengths = [1,K-j,K-j-1]
        p = [e,(1-alpha)*(1-j/K),alpha*(1-(j+1)/K)]
    p = np.array(p)
    B = np.array([uniform(K,m) for m in lengths])
    # One positive entry against the uniform simulator in every A branch.
    margins = np.abs(B-1/K).sum(axis=1)/2-envelope(K,eps)/2
    A = np.tile(1/K-margins[:,None]/(K-1),(1,K))
    A[:,0] = 1/K+margins
    return p,A,B


def subsets(n):
    for k in range(1,n):
        yield from combinations(range(n),k)


def mass_bound(p,K,eps):
    best = simple = 0.
    for R in subsets(len(p)):
        r = sum(p[i] for i in R)
        u = min(1-r,eps)
        t = min(u,(sqrt(K)-1)*r)
        simple = max(simple,r*u/(r+u))
        best = max(best,r*t/(r+t)-t/K)
    check(best <= simple+TOL)
    return best


def fixed_optimum(p,K,eps):
    """Enumerate receiver supports, then fill available mass greedily."""
    best,rows = 0.,[1]*len(p)
    for R in subsets(len(p)):
        for sizes in product(range(2,K),repeat=len(R)):
            left = min(eps,1-sum(p[i] for i in R))
            gain = 0.
            for m,i in sorted(zip(sizes,R),reverse=True):
                t = min(left,p[i]*(K-m)/m)
                gain += t*(m-1)/K
                left -= t
            if gain>best:
                best,rows = gain,[1]*len(p)
                for i,m in zip(R,sizes):
                    rows[i] = m
    return best,np.array([uniform(K,m) for m in rows])


def main():
    rng = np.random.default_rng(381075)
    sharp = random = exhaustive = fixed = 0
    # Include zero budget, interpolation points, knots, and post-peak cases.
    for d in [2,3,4,5]:
        K = d*d
        basis = bell_basis(d)
        for eps in np.arange(2*K+1)/(2*K):
            p,A,B = extremizer(K,eps)
            H = envelope(K,eps)
            a,qa = solve(p,A,eps)
            b,qb = solve(p,B,eps)
            check(abs(a)<TOL and abs(b-H)<TOL)
            check(abs(norm(p,B,p)-norm(p,A,p)-H/2)<TOL)
            check(abs(norm(p,A,qa)-norm(p,B,qb)-H/2)<TOL)
            bell(p,A,qa,basis)
            bell(p,B,qb,basis)
            sharp += 1
        for _ in range(24):
            n = rng.integers(2,5)
            p = rng.dirichlet(np.ones(n)*2)
            eps = rng.uniform()
            # Nonuniform random rows, some with exact zero entries.
            rows = rng.dirichlet(np.ones(K)*.6,n)
            rows *= rng.random((n,K))>.25
            rows[:,0] += .01
            rows /= rows.sum(axis=1,keepdims=True)
            gain,q = solve(p,rows,eps)
            check(-TOL < gain < min(mass_bound(p,K,eps),envelope(K,eps))+TOL)
            bell(p,rows,q,basis)
            random += 1
            if K<=9:
                optimum,witness = fixed_optimum(p,K,eps)
                g,_ = solve(p,witness,eps)
                check(gain<=optimum+TOL and abs(g-optimum)<TOL)
                check(g<=min(mass_bound(p,K,eps),envelope(K,eps))+TOL)
                fixed += 1
        # Independent LP sweep over all support choices for small flag laws.
        for p in ([np.array([.17,.31,.52])] if K==4 else
                  [np.array([.13,.87])] if K==9 else []):
            for eps in [.08,.4]:
                gains = [solve(p,np.array([uniform(K,m) for m in sizes]),eps)[0]
                         for sizes in product(range(1,K+1),repeat=len(p))]
                check(abs(max(gains)-fixed_optimum(p,K,eps)[0])<TOL)
                exhaustive += len(gains)
    print(sharp,'sharp gain and reversal examples passed')
    print(random,'random flag and Weyl row comparisons passed')
    print(fixed,'fixed-law optimum witnesses passed')
    print(exhaustive,'support tuples in four complete LP sweeps passed')
    print('Absolute tolerance:',TOL)


if __name__ == '__main__':
    main()
