"""Check the phase-covariant broadcast frontier by independent LP bounds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import floor, sqrt

import numpy as np
from scipy.optimize import linprog


def two_point(k, mean, low, high, origin):
    """Mass at two grid points with the requested mean."""
    result = np.zeros(k+1)
    if low == high:
        result[low-origin] = 1.
    else:
        fraction = np.clip((mean-low)/(high-low), 0., 1.)
        result[low-origin] = 1.-fraction
        result[high-origin] = fraction
    return result


def adjacent(k, mean, origin, upper):
    low = min(floor(mean), upper-1)
    return two_point(k, mean, low, low+1, origin)


def closed(k, x, y):
    """Closed-form frontier and the attaining sector probabilities."""
    length = k+1
    grid = np.arange(1., length+1.)
    g = (length-grid)/grid
    a_near = adjacent(k, x, 1, length)
    if x == length or y == 0:
        b = two_point(k, y, 0, k, 0)
        return 0., a_near, b, "zero"
    cp_limit = (length-x)/np.dot(a_near, g)
    if y <= cp_limit+5e-13:
        b = np.r_[0., y*a_near[:-1]*g[:-1]/(length-x)]
        b[0] = max(0., 1.-b.sum())
        return sqrt((length-x)*y)/k, a_near, b, "CP"

    low = min(floor(x), k-1)
    a_near = two_point(k, x, low, low+1, 1)
    a_wide = two_point(k, x, 1, k, 1)
    f = 1/g[:-1]
    f_near = np.dot(a_near[:-1], f)
    f_wide = np.dot(a_wide[:-1], f)
    lower = length-x/f_near
    upper = length-x/f_wide
    if y < lower-5e-13:
        a = a_near
        b = two_point(k, y, low, low+1, 0)
        regime = "adjacent"
    elif y <= upper+5e-13:
        target = x/(length-y)
        mix = np.clip((target-f_near)/(f_wide-f_near), 0., 1.) if f_wide > f_near+1e-14 else 0.
        a = (1.-mix)*a_near+mix*a_wide
        b = np.r_[0., (length-y)*a[:-1]*f/x]
        return sqrt(x*(length-y))/k, a, b, "complement"
    else:
        a = a_wide
        b = two_point(k, y, 1, k, 0)
        regime = "end"
    amplitude = np.sqrt(grid[:-1]*(length-grid[:-1]))
    return np.dot(amplitude, np.sqrt(a[:-1]*b[1:]))/k, a, b, regime


def unconditional_lp(k, x, y):
    """Primal/upper bracket by LP outer approximation of each cone.

    Each cut uses Young's inequality 2t <= d p+q/d. The coherence
    computed from a solution's populations is independently feasible.
    No information about the active sectors or branch labels is used.
    """
    size = 3*k+2
    a_column = np.arange(k+1)
    b_column = np.arange(k+1) + k+1
    t_column = np.arange(k) + 2*(k+1)
    objective = np.zeros(size)
    grid = np.arange(1., k+1)
    objective[t_column] = -np.sqrt(grid*(k+1-grid))/k
    equality = np.zeros((4,size))
    equality[0,a_column] = 1.
    equality[1,a_column] = np.arange(1.,k+2)
    equality[2,b_column] = 1.
    equality[3,b_column] = np.arange(k+1)
    b_eq = [1.,x,1.,y]
    cuts = []
    def add_cut(m, ratio):
        row = np.zeros(size)
        row[a_column[m]] = -ratio
        row[b_column[m+1]] = -1/ratio
        row[t_column[m]] = 2.
        cuts.append(row)
    bounds = [(0.,1.)] * size
    if x == 1 or x == k+1:
        fixed_a = int(x)-1
        for m in range(k+1):
            bounds[a_column[m]] = (0.,0.) if m != fixed_a else (1.,1.)
            if m < k and m != fixed_a:
                bounds[t_column[m]] = (0.,0.)
    if y == 0 or y == k:
        fixed_b = int(y)
        for m in range(k+1):
            bounds[b_column[m]] = (0.,0.) if m != fixed_b else (1.,1.)
            if m > 0 and m != fixed_b:
                bounds[t_column[m-1]] = (0.,0.)
    for m in range(k):
        for ratio in (.01,.1,1.,10.,100.):
            add_cut(m,ratio)
    best_lower = 0.
    for iteration in range(45):
        result = linprog(objective, A_ub=cuts, b_ub=np.zeros(len(cuts)),
                         A_eq=equality, b_eq=b_eq, bounds=bounds, method="highs",
                         options={"dual_feasibility_tolerance":1e-10,
                                  "primal_feasibility_tolerance":1e-10})
        if not result.success:
            raise ArithmeticError((x,y,result.message))
        a = result.x[a_column[:-1]]
        b = result.x[b_column[1:]]
        t = result.x[t_column]
        true_t = np.sqrt(np.maximum(a,0)*np.maximum(b,0))
        lower = np.dot(-objective[t_column], true_t)
        upper = -result.fun
        best_lower = max(lower, best_lower)
        if upper-best_lower <= 2e-7:
            return best_lower, upper, iteration+1
        for m in np.flatnonzero(t-true_t > 3e-10):
            ratio = np.clip(sqrt(max(b[m],1e-17)/max(a[m],1e-17)),1e-6,1e6)
            add_cut(m,ratio)
    raise ArithmeticError((k,x,y,best_lower,upper,"LP bracket failed to close"))


def check_choi(k, x, y, value, a, b):
    """Build the attaining full computational-basis Choi matrix."""
    assert abs(a.sum()-1.) < 4e-11 and abs(b.sum()-1.) < 4e-11
    assert abs(np.dot(a,np.arange(1,k+2))-x) < 4e-11
    assert abs(np.dot(b,np.arange(k+1))-y) < 4e-11
    dim = 1 << k
    counts = np.array([index.bit_count() for index in range(dim)])
    dicke = np.zeros((k+1,dim))
    for m in range(k+1):
        subset = counts == m
        dicke[m,subset] = 1./sqrt(int(subset.sum()))
    vectors = np.zeros((k+2,2,dim))
    for m in range(k):
        vectors[m,0] = sqrt(a[m])*dicke[m]
        vectors[m,1] = sqrt(b[m+1])*dicke[m+1]
    vectors[k,0] = sqrt(a[k])*dicke[k]
    vectors[k+1,1] = sqrt(b[0])*dicke[0]
    flat = vectors.reshape(k+2,2*dim)
    choi = flat.T@flat / 2.
    assert np.linalg.norm(np.trace(choi.reshape(2,dim,2,dim),axis1=1,axis2=3)-np.eye(2)/2) < 2e-11
    p_zero = 1-(x-1)/k
    p_one = y/k
    expected = np.array([[p_zero,0,0,value],[0,1-p_zero,0,0],
                         [0,0,1-p_one,0],[value,0,0,p_one]])/2
    for position in range(k):
        data = choi.reshape((2,)*(2*k+2))
        data = np.moveaxis(data,(0,position+1,k+1,k+2+position),(0,1,k+1,k+2))
        marginal = np.trace(data.reshape(4,dim//2,4,dim//2),axis1=1,axis2=3)
        assert np.max(abs(marginal-expected)) < 2e-10


def chen_two_receiver(p_zero, p_one):
    """Invert the two-qubit symmetric-extension purity criterion.

    Chen, Ji, Kribs, Lütkenhaus and Zeng, Phys. Rev. A 90, 032318.
    """
    diag = np.array([p_zero,1-p_zero,1-p_one,p_one])/2
    purity_difference=2*(diag[0]*diag[2]+diag[1]*diag[3])
    def feasible(c):
        determinant = (1-p_zero)*(1-p_one)*max(0.,p_zero*p_one-c*c)/16
        return c*c/2 <= purity_difference+4*sqrt(determinant)
    lo,hi=0.,sqrt(p_zero*p_one)
    if feasible(hi):
        return hi
    for _ in range(55):
        midpoint=(lo+hi)/2
        if feasible(midpoint):
            lo=midpoint
        else:
            hi=midpoint
    return (lo+hi)/2


def check_two_receiver():
    for p in np.linspace(0.,1.,21):
        for q in np.linspace(0.,1.,21):
            value=closed(2, 1+2*(1-p),2*q)[0]
            reference=chen_two_receiver(p,q)
            if abs(reference-value)>4e-10:
                raise ArithmeticError((p,q,value,reference))
    print("441 two-receiver grid points agree with the Chen et al. criterion")


def test():
    rng = np.random.default_rng(129)
    regimes = {}
    maximum_bracket = 0.
    maximum_error = 0.
    maximum_iters = 0
    for k in range(2,9):
        ratios = [(0.,0.),(0.,1.),(1.,0.),(1.,1.),(0.,.3),(.35,1.),(.49,0.),(1.,.52)]
        ratios.extend((i/13,j/13) for i in (2,4,7,10,12) for j in (2,4,7,10,12))
        ratios.extend(rng.uniform(.01,.99,(30,2)))
        for p_zero,p_one in ratios:
            x,y=1+k*(1-p_zero), k*p_one
            formula,a,b,regime=closed(k,x,y)
            lower,upper,iters=unconditional_lp(k,x,y)
            if formula < lower-2e-8 or formula > upper+2e-8:
                raise ArithmeticError((k,x,y,regime,formula,lower,upper))
            check_choi(k,x,y,formula,a,b)
            maximum_bracket=max(maximum_bracket,upper-lower)
            maximum_error=max(maximum_error,abs(formula-(upper+lower)/2))
            maximum_iters=max(maximum_iters,iters)
            regimes[regime]=regimes.get(regime,0)+1
    print(f"{sum(regimes.values())} full-basis Choi and unrestricted-sector LP checks passed")
    print("Regimes checked:", ", ".join(f"{key}={regimes[key]}" for key in sorted(regimes)))
    print(f"Largest LP bracket: {maximum_bracket:.2g}; largest midpoint error: {maximum_error:.2g}")
    print(f"Largest LP iteration count: {maximum_iters}")
    check_two_receiver()


if __name__=="__main__":
    test()
