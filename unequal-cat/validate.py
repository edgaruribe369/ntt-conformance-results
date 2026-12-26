"""Check unequal cat thresholds and the uniform whole-component loss formula."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from itertools import combinations
from math import pi, sqrt
import random

import numpy as np


def threshold(closed, opened):
    """Return the smaller branch probability needed with no free component."""
    if closed == 0:
        return 1/opened
    if closed == 1:
        return 1/opened if opened else 1
    return 1/(opened + closed/2)


def mix(first, second, amount):
    result = {word: sqrt(1-amount)*a for word, a in first.items()}
    for word, amplitude in second.items():
        if word in result:
            raise ArithmeticError("Overlapping witness supports")
        result[word] = sqrt(amount)*amplitude
    return result


def word(indices):
    return sum(1 << i for i in indices)


def perfect(closed, opened, free, p):
    """Return a sparse signal in component-bit coordinates, or None."""
    components = closed + opened + free
    universe = (1 << components)-1
    if free:
        constrained = closed + opened
        if constrained == 1 and closed == 1 and free == 1:
            return None
        if constrained == 0:
            # No erasures except possible empty loss.
            return {1: sqrt(1-p), universe ^ 1: sqrt(p)}
        if constrained == 1 and closed == 1:
            left = 1 << constrained
        else:
            left = universe ^ ((1 << constrained)-1)
        return {left: sqrt(1-p), universe ^ left: sqrt(p)}

    p_min = threshold(closed, opened)
    if p < p_min - 1e-15:
        return None
    if abs(p-.5) < 1e-15 and p_min >= .5-1e-15:
        for candidate in range(1, universe):
            if all(not (mask == 1 << i)
                   for mask in (candidate, universe ^ candidate) for i in range(closed)):
                return {candidate: 1/sqrt(2), universe ^ candidate: 1/sqrt(2)}
        return None
    base = {}
    if closed == 0:
        for i in range(opened):
            base[1 << i] = sqrt(p_min)
    elif closed == 1:
        for i in range(1, opened+1):
            base[(1 << i) | int(i == 1)] = sqrt(p_min)
    else:
        for i in range(closed, closed+opened):
            base[1 << i] = sqrt(p_min)
        for i,j in combinations(range(closed), 2):
            base[(1 << i) | (1 << j)] = sqrt(p_min/(closed-1))
    mirror = {}
    for mask, amplitude in base.items():
        sign = 1
        if components == 4 and closed == 3 and mask == 1 << 3:
            sign = -1
        if components == 5 and closed == 5:
            i,j = [i for i in range(5) if mask & (1 << i)]
            sign = 1 if j-i in (1,4) else -1
        mirror[universe ^ mask] = sign*amplitude
    return mix(base, mirror, (p-p_min)/(1-2*p_min))


def partition(closed, opened, free):
    """Return an erasure law realizing these component types."""
    blocks = []
    losses = []
    end = 0
    for size in [1]*closed + [3]*opened + [1]*free:
        blocks.append(set(range(end,end+size)))
        end += size
    losses.extend(blocks[:closed])
    for block in blocks[closed:closed+opened]:
        a,b,c = sorted(block)
        losses.extend(({a,b},{b,c}))
    return blocks, losses


def expand(states, blocks):
    return {word(j for i,b in enumerate(blocks) if mask & (1 << i) for j in b): a
            for mask,a in states.items()}


def decoded(p, sites, loss, states):
    outside = word(loss)
    inside = ((1 << sites)-1) ^ outside
    rows = [{}, {}]
    for mask,a in states.items():
        retained = mask & inside
        if retained == 0 or retained == inside:
            continue
        if mask & outside == 0:
            rows[0][retained] = a*sqrt(1-p)
        elif mask & outside == outside:
            rows[1][retained] = a*sqrt(p)
    diag = [sum(abs(a)**2 for a in row.values()) for row in rows]
    overlap = sum(a.conjugate()*rows[1].get(pattern,0) for pattern,a in rows[0].items())
    det = max(0,diag[0]*diag[1]-abs(overlap)**2)
    return sqrt(sum(diag)+2*sqrt(det))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def validate_perfect():
    tests = 0
    for closed in range(8):
        for opened in range(8-closed):
            for free in range(4):
                if closed + opened + free < 2:
                    continue
                blocks, losses = partition(closed,opened,free)
                sites = sum(map(len,blocks))
                if free:
                    if closed == free == 1 and not opened:
                        probabilities = []
                    else:
                        probabilities = [.001,.173,.5]
                else:
                    p_min = threshold(closed,opened)
                    probabilities = sorted(set([p_min, (.5+p_min)/2, .5])) if p_min <= .5 else []
                for p in probabilities:
                    states = perfect(closed,opened,free,p)
                    require(states is not None, "Expected perfect certificate")
                    require(abs(sum(abs(a)**2 for a in states.values())-1)<1e-13,
                            "Invalid normalization")
                    full_states = expand(states,blocks)
                    require(all(abs(decoded(p,sites,loss,full_states)-1)<1e-12 for loss in losses),
                            f"Imperfect code {(closed,opened,free,p)}")
                    tests += 1
    print(f"{tests} perfect witnesses passed direct masked response checks")


def phase_matrix(r):
    """A symmetric unit-modulus array with vanishing offdiagonal row sums."""
    entries = {}
    if r % 2:
        for i,j in combinations(range(r),2):
            d = min(j-i, r-(j-i))
            entries[i,j] = exp(4j*pi*(d-1)/(r-1))
    else:
        for color in range(r-1):
            phase = exp(2j*pi*color/(r-1))
            entries[color,r-1] = phase
            for offset in range(1,r//2):
                pair = tuple(sorted(((color+offset)%(r-1),(color-offset)%(r-1))))
                entries[pair] = phase
    return entries


def signed_pair_weights(r):
    """Give equal-modulus edge amplitudes with real signs and zero row sums."""
    if r % 2 == 0:
        return {tuple(sorted((i, (i+1)%r))): (-1)**i for i in range(r)}
    return {tuple(sorted((i, (i+step)%r))): sign
            for i in range(r) for step,sign in ((1,1),(2,-1))}


def uniform_loss_witness(r, p, sparse=False):
    if p >= 2/r:
        return 1, perfect(r,0,0,p)
    if p > 1/(2*r-3):
        amount = 1
        upper = sqrt((1-p)*(r-2)/r)+sqrt(2*p/r)
    else:
        amount = min(1,2*p*(r-1)/(1+p))
        upper = sqrt((r-1)*(1+p)/r)
    states = {1 << i: sqrt((1-amount)/r) for i in range(r)}
    phases = signed_pair_weights(r) if sparse else phase_matrix(r)
    for (i,j),phase in phases.items():
        states[(1 << i) | (1 << j)] = phase*sqrt(amount/len(phases))
    return upper,states


def test_uniform_loss():
    rng = random.Random(637)
    tests = 0
    for r in range(4,14):
        # Deliberately include both exact boundaries.
        probabilities = sorted({.01,.1,.2,.5,1/(2*r-3),2/r})
        for p in probabilities:
            upper, states = uniform_loss_witness(r,p)
            seen = sum(decoded(p,r,{i},states) for i in range(r))/r
            require(abs(upper-seen)<1e-12, f"Uniform loss bound differs at {(r,p)}")
            _, sparse = uniform_loss_witness(r,p,sparse=True)
            seen = sum(decoded(p,r,{i},sparse) for i in range(r))/r
            require(abs(upper-seen)<1e-12, f"Sparse real witness differs at {(r,p)}")
            tests += 1
        # Include unequal block sizes and arbitrary bit words outside
        # the block-constant code subspace.
        blocks = [{0,1}] + [{j} for j in range(2,r+1)]
        p = .127
        upper, states = uniform_loss_witness(r,p)
        seen = sum(decoded(p,r+1,b,expand(states,blocks)) for b in blocks)/r
        require(abs(upper-seen)<1e-12, "Repetition-block witness differs")
        for _ in range(20):
            prefixes = rng.sample(range(1,(1 << (r+1))-1),25)
            votes = np.array([complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in prefixes])
            states = dict(zip(prefixes,votes/np.linalg.norm(votes)))
            seen = sum(decoded(p,r+1,block,states) for block in blocks)/r
            require(seen <= upper+1e-12, "Unmodeled words exceed upper bound")
    print(f"{tests} uniform loss scenarios attained their upper bounds with both phase constructions")
    print("10 block lifts and 200 non-block-constant trials passed")


def direct_tensor_checks():
    """Compare the sparse two-row formula to a complete partial trace."""
    checks = 0
    for p in (.1,.25,.5):
        optimum, logical = uniform_loss_witness(4,p,sparse=True)
        blocks = [{0,1},{2},{3},{4}]
        signal = np.zeros(32,dtype=complex)
        anchor = np.zeros(32)
        anchor[0],anchor[-1] = sqrt(1-p),sqrt(p)
        for mask, a in expand(logical,blocks).items():
            reversed_index = sum(1 << (4-i) for i in range(5) if mask & (1 << i))
            signal[reversed_index] = a
        for mask in blocks:
            outside = sorted(mask)
            inside = sorted(set(range(5))-mask)
            shape = (2**len(inside),2**len(outside))
            a,b = [state.reshape((2,)*5).transpose(inside+outside).reshape(shape)
                   for state in (anchor,signal)]
            cross = a@b.conj().T
            _,basis = np.linalg.eigh(a@a.conj().T)
            kernels = basis[:,:shape[0]-2]
            norm = np.linalg.svd(cross@kernels,compute_uv=False).sum()
            require(abs(norm-optimum)<1e-12, "Full-state partial trace differs")
            checks += 1
    print(f"{checks} full tensor and singular value comparisons passed")


if __name__ == "__main__":
    validate_perfect()
    test_uniform_loss()
    direct_tensor_checks()
