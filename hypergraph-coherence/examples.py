"""Independent checks of obstruction encoders and the coloring criterion."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
from math import sqrt
import random

import numpy as np

from masks import find_obstruction
from verify import require, response_projector


def cat_signal(sites, color):
    labels = np.zeros(2**sites)
    first = sum(1 << (sites - 1 - j) for j in color)
    labels[first] = 1/sqrt(2)
    labels[(2**sites - 1) ^ first] = 1/sqrt(2)
    return labels


def check_decoder(sites, color, masks):
    """Verify equal exterior marginals, zero cross marginal, and unit coherence."""
    anchor = cat_signal(sites, ())
    signal = cat_signal(sites, color)
    for mask in masks:
        retained = sorted(mask)
        lost = sorted(set(range(sites)) - set(mask))
        order = retained + lost
        shape = 2**len(retained), 2**len(lost)
        u, v = [state.reshape([2]*sites).transpose(order).reshape(shape)
                for state in (anchor, signal)]
        require(np.linalg.norm(u.T @ u - v.T @ v) < 1e-12,
                "Exterior marginals differ")
        require(np.linalg.norm(u.T @ v) < 1e-12, "Nonzero exterior cross marginal")
        u_rows, _, _ = np.linalg.svd(u, full_matrices=True)
        rank = np.linalg.matrix_rank(u)
        cross = u @ v.T @ u_rows[:, rank:]
        require(abs(np.linalg.svd(cross, compute_uv=False).sum() - 1) < 1e-12,
                "Decoded amplitude differs from one")


def coloring_by_components(sites, masks):
    components = [{i} for i in range(sites)]
    universe = set(range(sites))
    erased = [universe - set(mask) for mask in masks]
    for loss in erased:
        if not loss:
            continue
        touched = [component for component in components if loss & component]
        components = [component for component in components if not loss & component]
        components.append(set.union(*touched))
    if len(components) >= 4:
        return components[0] | components[1]
    uncovered = [component for component in components if component not in erased]
    if len(components) == 3 and uncovered:
        return uncovered[0]
    if len(components) == 2 and len(uncovered) == 2:
        return uncovered[0]
    return None


def coloring_by_search(sites, masks):
    universe = set(range(sites))
    for size in range(1, sites):
        for subset in combinations(universe, size):
            first = set(subset)
            second = universe - first
            if all(mask & first and mask & second
                   and ((universe - mask) <= first or (universe - mask) <= second)
                   for mask in masks):
                return first
    return None


def check_colorings():
    rng = random.Random(28121)
    count = 0
    for n in range(3, 9):
        choices = [set(j for j in range(n) if bits & (1 << j))
                   for bits in range(1, (1 << n) - 1)]
        for _ in range(90):
            masks = rng.sample(choices, rng.randint(1, min(6, len(choices))))
            actual = coloring_by_components(n, masks)
            expected = coloring_by_search(n, masks)
            require((actual is None) == (expected is None),
                    "Component rule differs from exhaustive colorings")
            if actual is not None:
                check_decoder(n, actual, masks)
            count += 1
    print(f"{count} cat coloring tests matched exhaustive search")


def check_minimal_families():
    rng = random.Random(4171)
    count = 0
    for masks_count in range(4, 8):
        for marked_count in range(2, masks_count):
            for _ in range(4):
                tagged = set(rng.sample(range(masks_count), marked_count))
                unmarked = sorted(set(range(masks_count)) - tagged)
                mark = unmarked[0] if len(unmarked) == 1 else masks_count
                sites = masks_count + (mark == masks_count)
                masks = [set(range(masks_count)) - {i} for i in range(masks_count)]
                if mark == masks_count:
                    for i in tagged:
                        masks[i].add(mark)
                require(find_obstruction(sites, mark, masks) is not None,
                        "Expected a minimal obstruction")
                require(not set.intersection(*masks), "Obstruction has common site")
                for i in range(masks_count):
                    require(set.intersection(*(masks[:i] + masks[i+1:])),
                            "Obstruction lacks minimality")
                color = set(sorted(tagged)[:2])
                check_decoder(sites, color, masks)
                count += 1
    print(f"{count} obstruction encoders verified by partial traces")


def check_approximate_mark():
    masks = [(0, 1, 3), (0, 2, 3), (1, 2, 3), (1, 4)]
    weights = np.array([0.3, 0.3, 0.4, 0.2])
    for site in range(5):
        require(sum(w for w, mask in zip(weights, masks) if site in mask) <= 1,
                "Worked weights violate a degree cap")
    for h in (0., .001, .1, .4):
        ideal = np.array([0., .43, .71, .25, .54])
        state = ideal.copy()
        state[0] = h
        bound = np.zeros((32, 32))
        for w, mask in zip(weights, masks):
            p0 = response_projector(ideal, mask)
            p1 = response_projector(state, mask)
            require(np.linalg.norm(p1-p0, ord=2) <= h + 1e-12,
                    "Support perturbation exceeds marked overlap")
            bound += w*p1
        require(np.linalg.eigvalsh(bound)[-1] <= 1+h*sum(weights)+1e-12,
                "Weighted perturbation bound failed")
    print("16 local support rotations and 4 weighted perturbations passed")


if __name__ == "__main__":
    check_minimal_families()
    check_colorings()
    check_approximate_mark()
