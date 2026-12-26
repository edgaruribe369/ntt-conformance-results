"""Verify the scalar reduction and the two GHZ recovery constructions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sin, sqrt
import itertools
import numpy as np


def cut_indices(length):
    labels = np.arange(2**length).reshape((2,)*length)
    return [np.moveaxis(labels, (i, (i+1)%length), (0, 1)).reshape(4, -1)
            for i in range(length)]


def objective(weight, l, r, phase):
    case = np.exp(1j*(np.roll(phase,-1)-phase))
    return len(l)+2*np.real(np.vdot(r, (weight-(1-weight)*case.conj())*np.roll(l,-1)))


def full_state(weight, l, r, phase, cuts):
    """Build the excitation sum and check its score by partial trace."""
    n = len(cuts)
    state = np.zeros(2**n,complex)
    state[0], state[-1] = np.sqrt(weight), np.exp(0.37j)*np.sqrt(1-weight)
    result = np.zeros_like(state)
    for i,cut in enumerate(cuts):
        maps = np.zeros((4,4),complex)
        maps[[2,1],0] = [l[i],r[i]]
        maps[[2,1],3] = np.exp(1j*phase[i])*np.array([-r[i].conjugate(),l[i].conjugate()])
        np.testing.assert_allclose(maps[:,[0,3]].conj().T@maps[:,[0,3]],
                                   np.eye(2), atol=2e-14, rtol=0)
        result[cut] += maps@state[cut]
    norm = np.linalg.norm(result)
    assert norm > 0 and abs(np.vdot(state,result)) < 1e-12
    signal = result/norm
    score = 0.
    for cut in cuts:
        # A@B^dagger is the partial trace of |reference><signal|.
        cross = state[cut]@signal[cut].conj().T
        score += np.linalg.svd(cross[:,[1,2]],compute_uv=False).sum()
    assert score>=norm-1e-12
    return norm**2


def witness(n, weight, path):
    j = np.arange(n)
    if path:
        assert n%2==1
        k = n//2
        p = np.where(j%2, (k-j//2)/(k+1), (j//2)/k)
        phase = pi*j
        expected_gain = sqrt(n*n-1)
    else:
        p = np.full(n,.5)
        phase = 2*pi*(n//2)*j/n
        expected_gain = n*sqrt(1-4*weight*(1-weight)*sin(pi/(2*n))**2) if n%2 else n
    coefficient = weight-(1-weight)*np.exp(-1j*(np.roll(phase,-1)-phase))
    r = np.sqrt(1-p)*np.exp(1j*np.angle(coefficient))
    return np.sqrt(p),r,phase,n+expected_gain


def upper_gain(length, weight):
    """One weaker edge bound, including its small-weight branch."""
    assert length%2==1
    k = length//2
    d = sqrt(1-4*weight*(1-weight)*sin(pi/(2*length))**2)
    charge = max(d,sqrt(k/(k+1)))
    return (k+1)*charge+k/charge


def ghz_checks():
    rng = np.random.default_rng(282871)
    samples = 0
    witnesses = 0
    for n in range(5,13):
        cuts = cut_indices(n)
        for _ in range(50):
            maps = rng.normal(size=(2,n))+1j*rng.normal(size=(2,n))
            l,r = maps/np.linalg.norm(maps,axis=0)
            phase = rng.uniform(-pi,pi,size=n)
            weight = rng.uniform(.001,.999)
            value = objective(weight,l,r,phase)
            assert abs(full_state(weight,l,r,phase,cuts)-value)<1e-11
            bound = n+upper_gain(n,weight) if n%2 else 2*n
            assert value <= bound+1e-11
            samples += 1
        for weight in (.01,.1,.35,.5,.7,.98):
            for path in ([False,True] if n%2 else [False]):
                l,r,phase,expected = witness(n,weight,path)
                assert abs(objective(weight,l,r,phase)-expected)<1e-11
                assert abs(full_state(weight,l,r,phase,cuts)-expected)<1e-11
                witnesses += 1
    print(f"{samples} scalar reductions and {witnesses} explicit constructions matched the full tensors.")
    n = 5
    uniform = sqrt(witness(n,.5,False)[-1])/n
    path = sqrt(witness(n,.5,True)[-1])/n
    upper = sqrt(n+upper_gain(n,.5))/n
    # Round the lower and upper endpoints outward.
    assert uniform<path<upper<sqrt(2/n)
    assert 0.62925287398<path<0.62925287399
    assert 0.63106557495<upper<0.63106557496
    print(f"Balanced five-qubit case, uniform {uniform:.11f}, path {path:.11f}, upper {upper:.11f}.")


def local_gain(u, y, p):
    n = len(u)
    theta = pi/4+u
    gaps = pi/n+y
    w = np.sqrt(1-p*np.sin(gaps/2)**2)
    return 2*np.dot(w*np.sin(theta),np.roll(np.cos(theta),-1))


def stability_checks():
    rng = np.random.default_rng(633761)
    comparisons = 0
    for n in (5,7,9,11):
        t = pi/n
        for p in (.19,.32,.64,.9,1.):
            w = sqrt(1-p*sin(t/2)**2)
            derivative = -p*np.sin(t)/(4*w)
            curvature = -p*np.cos(t)/(4*w)-derivative**2/w
            # The optimizer of the quadratic in the gap perturbation.
            near_pi = np.cos(2*pi*(n//2)*np.arange(n)/n)
            slope = near_pi-np.roll(near_pi,-1)
            y_max = -derivative*slope/curvature
            q_max = (-w*np.sum((near_pi+np.roll(near_pi,-1))**2)
                     +2*derivative*np.dot(y_max,slope)+curvature*np.dot(y_max,y_max))/2
            if p < 1.:
                assert q_max < 0.
            else:
                assert abs(q_max) < 1.e-12
            for _ in range(10):
                u = rng.normal(size=n)
                y = rng.normal(size=n)
                y -= np.mean(y)
                q = (-w*np.sum((u+np.roll(u,-1))**2)
                     +2*derivative*np.dot(y,u-np.roll(u,-1))+curvature*np.dot(y,y))/2
                h = 1.e-3
                numeric = (local_gain(h*u,h*y,p)+local_gain(-h*u,-h*y,p)
                           -2*local_gain(np.zeros(n),np.zeros(n),p))/(2*h*h)
                assert abs(q-numeric)<4.e-5
                comparisons += 1
    print(f"{comparisons} second-variation checks at uniform winding passed.")


def quartic_checks():
    for n in (5,7,9,11,51):
        h = pi/(2*n)
        x = np.tan(h)**2
        target = (1+x)*(x*x-x+2)/(16*(1-x)**2)
        v = np.cos(2*pi*(n//2)*np.arange(n)/n)
        eye = np.eye(n)
        operator = eye+eye[(np.arange(n)+1)%n]

        def gain(epsilon):
            w = np.cos(h+epsilon*v)
            charges = np.exp(np.linalg.solve(operator,2*np.log(w)))
            mass = np.linalg.solve(operator,np.roll(charges,-1))
            assert np.all((0<mass)&(mass<charges))
            b2 = mass/charges
            attained = 2*np.dot(w*np.sqrt(b2),np.sqrt(1-np.roll(b2,-1)))
            assert abs(attained-charges.sum())<2e-12
            return attained/(n*np.cos(h))

        step = .01
        estimate = (gain(step)+gain(-step)-2)/(2*step**4)
        assert target > 0 and abs(estimate-target)<1.e-5
    print("5 balanced quartic coefficients matched small-perturbation gains.")


def branch_data(c):
    a = np.zeros(32)
    a[0] = 1.
    b = np.array([1.])
    for h in c:
        b = np.kron(b,[h,np.sqrt(1-h**2)])
    return a,b


def boundary_checks():
    rng = np.random.default_rng(262026)
    cuts = cut_indices(5)
    lowest_margin = 10.
    for sites in itertools.combinations(range(5),3):
        for _ in range(50):
            c = rng.uniform(.001,.999,5)
            c[np.array(sites)] = 0.
            a,b = branch_data(c)
            total_a = np.zeros(32,complex)
            total_b = np.zeros(32,complex)
            for i,cut in enumerate(cuts):
                j = (i+1)%5
                pair_a = [1.,0.,0.,0.]
                pair_b = np.kron([c[i],np.sqrt(1-c[i]**2)],[c[j],np.sqrt(1-c[j]**2)])
                P,_,_ = np.linalg.svd(np.column_stack([pair_a,pair_b]),full_matrices=True)
                U,_ = np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))
                A = P[:,2:]@U@P[:,:2].T
                total_a[cut] += A@a[cut]
                total_b[cut] += A@b[cut]
            assert abs(total_a.conj()@total_b)<1e-12
            margin = 10-c.max()**2/16-max(np.linalg.norm(total_a)**2,np.linalg.norm(total_b)**2)
            assert margin >= -1.e-12
            lowest_margin = min(margin,lowest_margin)
    print(f"500 three-orthogonal-site tests passed, minimum margin {lowest_margin:.6g}.")


if __name__ == "__main__":
    ghz_checks()
    stability_checks()
    quartic_checks()
    boundary_checks()
