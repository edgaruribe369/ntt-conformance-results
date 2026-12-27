"""Check broadcast distance against an unrestricted occupation LP."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import sqrt

import numpy as np
from scipy.optimize import linprog, minimize_scalar


def occupations(total, dimension, floor=1):
    """Enumerate positive integer partitions, up to symbol relabeling."""
    if dimension == 1:
        yield (total,)
        return
    for first in range(floor, total // dimension + 1):
        for rest in occupations(total-first, dimension-1, first):
            yield first, *rest


@lru_cache(maxsize=None)
def matrices(dimension, count):
    counts = np.array(list(occupations(count+dimension-1, dimension)), dtype=float)
    diag = np.eye(dimension)[None, :, :]*counts[:, :, None]
    roots = np.sqrt(counts)
    return diag, roots[:, :, None]*roots[:, None, :]


def coordinates(rate, bell):
    """Three eigenvalue-group masses of the normalized Choi state."""
    return np.array((bell, rate-bell, 1-rate))


def support_atom(dimension, count, weights):
    """Optimize a linear functional over every occupation block, signed."""
    diag, gram = matrices(dimension, count)
    operator = ((weights[1]-weights[2])/count)*diag
    operator += ((weights[0]-weights[1])/(dimension*count))*gram
    eigenvalues, vectors = np.linalg.eigh(operator)
    label = np.argmax(eigenvalues[:, -1])
    if eigenvalues[label, -1] <= 0.:
        return coordinates(0., 0.)
    vector = vectors[label, :, -1]
    return coordinates(vector@diag[label]@vector/count,
                       vector@gram[label]@vector/(dimension*count))


def unrestricted_bracket(dimension, count, target, tolerance=2e-9):
    """Bracket distance by primal atoms and a full spectral dual witness."""
    atoms = [coordinates(0., 0.), coordinates(1., 1/dimension)]
    for direction in np.vstack((np.eye(3), -np.eye(3))):
        atoms.append(support_atom(dimension, count, direction))
    rhs = np.r_[target, -target]
    for iteration in range(70):
        columns = np.array(atoms).T
        primal = linprog(
            np.r_[np.zeros(len(atoms)), 1.],
            A_ub=np.column_stack((np.vstack((columns, -columns)), -np.ones(6))),
            b_ub=rhs,
            A_eq=np.r_[np.ones(len(atoms)), 0.][None, :],
            b_eq=[1.], bounds=(0., None), method="highs",
            options={"primal_feasibility_tolerance": 1e-10,
                     "dual_feasibility_tolerance": 1e-10},
        )
        if not primal.success:
            raise ArithmeticError(primal.message)
        upper = max(abs(columns@primal.x[:-1]-target))
        dual = primal.ineqlin.marginals
        weights = dual[:3]-dual[3:]
        row = support_atom(dimension, count, weights)
        lower = max(0., weights@(target-row))
        if upper-lower <= tolerance:
            if lower > upper + 2e-10:
                raise ArithmeticError((dimension, count, upper, lower))
            return lower, upper, iteration+1
        atoms.append(row)
    raise ArithmeticError((dimension, count, upper, lower, "certificate did not close"))


def positive_ceiling(dimension, count, rate):
    total = count+dimension-1
    low, remainder = divmod(total, dimension)
    balanced = (low,)*(dimension-remainder)+(low+1,)*remainder
    h = dimension/sum(1/n for n in balanced)
    q = sum(n*n for n in balanced)/total
    extreme = (count*count+dimension-1)/total
    p = count*rate
    if p <= h:
        return rate
    if p < q:
        mass = p-low
        value = sqrt((dimension-remainder)*low*(1-mass))
        value += sqrt(remainder*(low+1)*mass)
        return value**2/(dimension*count)
    if p <= extreme:
        return total/(dimension*count)
    mass = (p-1)/(count-1)
    return (sqrt(count*mass)+sqrt((dimension-1)*(1-mass)))**2/(dimension*count)


def negative_floor(dimension, count, rate):
    if rate == 0. or rate == 1.:
        return rate/dimension
    extreme = (count,)+(1,)*(dimension-1)
    second = ((count+2)//2,(count+1)//2)+(1,)*(dimension-2)
    inputs = tuple((np.diag(n), np.outer(np.sqrt(n),np.sqrt(n))) for n in (extreme,second))

    def neg_conjugate(slope):
        support = max(0., *(np.linalg.eigvalsh(slope*diag-dense)[-1]
                             for diag,dense in inputs))
        return support-slope*count*rate

    hi = 1.
    while neg_conjugate(hi) > neg_conjugate(hi*2):
        hi *= 2
    hi *= 2
    cusp = 2*(count+1-dimension)/(count-1)
    fitted = minimize_scalar(neg_conjugate, bounds=(0.,hi), method="bounded",
                             options={"xatol": 1e-12})
    sample = min(0., fitted.fun, neg_conjugate(max(0.,cusp)))
    return -sample/(dimension*count)


def invert_arc(high_count, low_count, target):
    """Invert sqrt(A)*sqrt(s)-sqrt(B)*sqrt(1-s)=sqrt(target)."""
    utmost = high_count+low_count
    state = (sqrt(high_count*target)+sqrt(max(0.,low_count*(utmost-target))))/utmost
    return state*state


def formula_distance(dimension, count, rate, bell):
    upper = positive_ceiling(dimension,count,rate)
    lower = negative_floor(dimension,count,rate)
    full = dimension*count
    if bell > upper+3e-12:
        edge = (count*count+dimension-1)/(count*(count+dimension-1))
        top = (count+dimension-1)/full
        if rate <= edge:
            return bell-upper, "upper/fixed"
        if bell-top >= rate-edge:
            return bell-top, "upper/tangent"
        s = invert_arc((dimension-1)*count,1.,full*(rate-bell))
        return rate-(1+(count-1)*s)/count, "upper/moving"
    if bell < lower-3e-12:
        strip = (dimension-1)*count+1
        edge = ((dimension-1)*count*count+1)/(count*strip)
        low_at_edge = edge-strip/full
        if rate <= edge:
            return lower-bell, "lower/fixed"
        if bell <= low_at_edge:
            return rate-bell-strip/full, "lower/tangent"
        s = invert_arc(count,dimension-1,full*bell)
        return rate-(1+(count-1)*s)/count, "lower/moving"
    return 0., "inside"


def rational_examples():
    Q = Fraction
    examples = [
        (Q(20,21),Q(5,9),Q(19,21),Q(32,63),Q(1,21),"upper/moving"),
        (Q(20,21),Q(1,9),Q(19,21),Q(8,63),Q(4,63),"lower/tangent"),
        (Q(74,75),Q(2,9),Q(73,75),Q(2,9),Q(1,75),"lower/moving"),
    ]
    masses = (Q(6,7),Q(6,7),Q(24,25))
    # Grouped extreme support certificate: (diag high, diag low, top eigenvalue).
    matrices = [(Q(9),Q(4),Q(10)), (Q(6),Q(1),Q(7)),
                (Q(63,4),Q(17,4),Q(65,4))]
    slopes = (Q(-2,3),Q(1),Q(25,12))
    for idx,(rate,bell,projected,projected_bell,required,branch) in enumerate(examples):
        estimate, case = formula_distance(3,3,float(rate),float(bell))
        assert abs(estimate-float(required)) < 2e-14
        assert case == branch
        delta_rate = rate-projected
        delta_bell = bell-projected_bell
        assert max(abs(delta_rate),abs(delta_bell),abs(delta_rate-delta_bell)) == required
        mass = masses[idx]
        assert (1+2*mass)/3 == projected
        cross = (mass*(1-mass)*6)
        cross_root = Q(6,7) if idx<2 else Q(12,25)
        assert cross_root**2 == cross
        sign = 1 if idx==0 else -1
        assert (3*mass+2*(1-mass)+2*sign*cross_root)/9 == projected_bell
        diag_high,diag_low,eigenvalue = matrices[idx]
        assert eigenvalue >= max(diag_high,diag_low)
        assert (eigenvalue-diag_high)*(eigenvalue-diag_low) == 6
        slope = slopes[idx]
        if idx == 0:
            assert projected_bell-slope*projected == eigenvalue/9
            witness = (bell-slope*rate-eigenvalue/9)/(1-slope)
        else:
            assert slope*projected-projected_bell == eigenvalue/9
            witness = (slope*rate-bell-eigenvalue/9)/slope
        assert witness == required
        lo,hi,_ = unrestricted_bracket(3,3,coordinates(float(rate),float(bell)))
        assert lo-2e-10 <= float(required) <= hi+2e-10
        print(f"Exact qutrit example {idx+1}: projected P={projected}, "
              f"Bell={projected_bell}, distance={required} ({case})")


def verify_diamond_norm():
    """Test the eigenvalue-group norm using explicit Weyl-channel actions."""
    rng = np.random.default_rng(17703)
    pairs = 0
    probes = 0
    for dimension in range(2,7):
        omega = np.exp(2j*np.pi/dimension)
        shift = np.roll(np.eye(dimension),1,axis=0)
        phase = np.diag(omega**np.arange(dimension))
        weyl = [np.linalg.matrix_power(shift,a)@np.linalg.matrix_power(phase,b)
                for a in range(dimension) for b in range(dimension)]
        for _ in range(7):
            first,second = rng.dirichlet(np.ones(3),size=2)
            group_difference = first-second
            norm = max(abs(group_difference))
            weights = np.r_[group_difference[0],
                            np.full(dimension-1,group_difference[1]/(dimension-1)),
                            np.full(dimension*(dimension-1),
                                    group_difference[2]/(dimension*(dimension-1)))]

            def trace_distance(amplitude):
                transformed = np.column_stack([(amplitude@unitary.T).ravel()
                                               for unitary in weyl])
                delta = (transformed*weights)@transformed.conj().T
                return sum(abs(np.linalg.eigvalsh(delta)))/2

            bell = np.eye(dimension)/sqrt(dimension)
            assert abs(trace_distance(bell)-norm) < 1e-12
            for _ in range(8):
                size = (dimension,dimension)
                state = rng.normal(size=size)+1j*rng.normal(size=size)
                state /= np.linalg.norm(state)
                assert trace_distance(state) <= norm+1e-12
                probes += 1
            pairs += 1
    print(f"{pairs} explicit Weyl diamond identities, {probes} independent purified input probes")


def torus_choi(classical, matched):
    """Form an unnormalized phase-covariant Choi matrix."""
    dimension = len(classical)
    result = np.diag(classical.T.ravel()).astype(complex)
    indices = np.arange(dimension)*(dimension+1)
    result[np.ix_(indices,indices)] = matched
    return result


def certify_torus_norm(classical, matched, dual, population, expected):
    """Evaluate an explicit dual and a purification lower bound."""
    delta = torus_choi(classical,matched)
    diagonal = np.abs(classical.copy())
    np.fill_diagonal(diagonal,np.real(np.diag(dual)))
    dominance = torus_choi(diagonal,dual)
    for sign in (-1,1):
        assert np.linalg.eigvalsh(dominance+sign*delta)[0] >= -1e-12
    dimension = len(classical)
    upper = max(np.diag(np.trace(dominance.reshape((dimension,)*4),
                                 axis1=1,axis2=3)).real)/2
    scaling = np.repeat(np.sqrt(population),dimension)
    image = scaling[:,None]*delta*scaling[None,:]
    lower = sum(abs(np.linalg.eigvalsh(image)))/2
    assert abs(upper-expected) < 1e-12 and abs(lower-expected) < 1e-12
    return sum(abs(np.linalg.eigvalsh(delta)))/(2*dimension)


def verify_torus_diamond():
    # Complex difference. For p=(1/2,1/3,1/6), weighted v,w are orthogonal.
    v = np.array([1.,1.,1.])
    w = np.array([1.,-1j,-3.+2j])
    outer_v,outer_w = np.outer(v,v),np.outer(w,w.conj())
    matched = (outer_v-outer_w)/100
    classical = np.array([[0.,-12.,12.],[12.,0.,0.],[-12.,12.,-12.]])/100
    assert np.max(abs(classical.sum(axis=0))) < 1e-15
    for sign in (-1,1):
        channel = np.eye(9)/3+sign*torus_choi(classical,matched)/2
        assert np.linalg.eigvalsh(channel)[0] > 0.
    uniform = certify_torus_norm(classical,matched,(outer_v+outer_w)/100,
                                 [1/2,1/3,1/6],.13)
    assert abs(uniform-(20+4*sqrt(19)/3)/200) < 1e-12
    print(f"Complex nonuniform torus pair: diamond .1300000000, Bell probe {uniform:.10f}")

    # A nonuniform qutrit channel with an exact two-output approximation.
    # The qubit sector uses the universal cloner, and input |2> prepares |00>.
    inputs = np.zeros((3,3,3,3))
    inputs[0,0,0,0] = inputs[1,1,1,1] = sqrt(2/3)
    inputs[0,0,1,1] = inputs[0,1,0,1] = sqrt(1/6)
    inputs[1,0,1,0] = inputs[1,1,0,0] = sqrt(1/6)
    inputs[2,0,0,2] = 1.
    clone_classical = np.array([[5/6,1/6,1.],[1/6,5/6,0.],[0.,0.,0.]])
    clone_matched = np.array([[5/6,2/3,0.],[2/3,5/6,0.],[0.,0.,0.]])
    for site in (1,2):
        reduction = np.moveaxis(inputs,site,1).reshape(9,-1)
        assert np.max(abs(reduction@reduction.T-
                          torus_choi(clone_classical,clone_matched))) < 1e-12
    classical = np.array([[.9,.1,1.],[.1,.9,0.],[0.,0.,0.]])-clone_classical
    matched = np.array([[.9,.8,0.],[.8,.9,0.],[0.,0.,0.]])-clone_matched
    dual = np.array([[2,1,0],[1,2,0],[0,0,0]])/15
    certify_torus_norm(classical,matched,dual,[.5,.5,0.],.1)
    assert 3*Fraction(1,4)*(Fraction(4,5)-Fraction(2,3)) == Fraction(1,10)
    print("Nonuniform qutrit compatibility approximation and qubit lower bound: 1/10")


def main():
    random = np.random.default_rng(17481)
    stats = Counter()
    max_gap = max_error = 0.
    max_iters = 0
    for dimension in range(2,6):
        for count in (2,3,4,7,12):
            targets = [(1.,1.), (1.,0.), (1.,0.2), (.9,.04), (.98,.98),
                       (.98,.28), (.7,.7), (.6,0.), (.92,.92),
                       (.95,.86), (.998,.34), (.98,.41)]
            targets.extend((p, p*z) for p,z in random.random((6,2)))
            for rate, bell in targets:
                target = coordinates(rate,bell)
                estimate, branch = formula_distance(dimension,count,rate,bell)
                lo, hi, iterations = unrestricted_bracket(dimension,count,target)
                err = max(lo-estimate,estimate-hi,0.)
                assert err < 1e-8, (dimension,count,rate,bell,estimate,branch,lo,hi)
                max_gap=max(max_gap,hi-lo)
                max_error=max(max_error,err)
                max_iters=max(max_iters,iterations)
                stats[branch]+=1
    print(f"{sum(stats.values())} full-occupation primal/dual distance certificates passed")
    print("Projection regimes:", dict(sorted(stats.items())))
    print(f"Largest numerical bracket {max_gap:.2g}, outside-bracket error {max_error:.2g}")
    print(f"Largest column-generation iteration count: {max_iters}")
    rational_examples()
    verify_diamond_norm()
    verify_torus_diamond()


if __name__ == "__main__":
    main()
