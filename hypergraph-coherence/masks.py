"""Test the marked-site criterion and return a minimal obstruction.

With no arguments, run cross-checks. A JSON input takes
{"sites": n, "marked": site, "masks": [[site, ...], ...]}.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
import json
from pathlib import Path
import random
import sys


def normalize(sites, marked, masks):
    """Convert masks to bit sets and omit full and empty masks."""
    if type(sites) is not int or sites < 2 or type(marked) is not int or not 0 <= marked < sites:
        raise ValueError("Expected an integer site count and an in-range marked site")
    full = (1 << sites) - 1
    encoded = set()
    for mask in masks:
        bits = 0
        for site in mask:
            if type(site) is not int or not 0 <= site < sites:
                raise ValueError(f"Site outside range: {site!r}")
            bits |= 1 << site
        if bits and bits != full:
            encoded.add(bits)
    return sorted(encoded)


def common_sites(masks, full):
    for mask in masks:
        full &= mask
    return full


def find_obstruction(sites, marked, masks):
    """Return the detecting pair and an inclusion-minimal empty intersection."""
    masks = normalize(sites, marked, masks)
    full = (1 << sites) - 1
    mark = 1 << marked
    incident = [mask for mask in masks if mask & mark]
    other = [mask for mask in masks if not mask & mark]
    for left, right in combinations((j for j in range(sites) if j != marked), 2):
        pair = (1 << left) | (1 << right)
        relevant = [mask for mask in incident if mask & pair]
        relevant += [mask for mask in other if mask & pair == pair]
        if common_sites(relevant, full):
            continue
        for mask in tuple(relevant):
            without = [candidate for candidate in relevant if candidate != mask]
            if not common_sites(without, full):
                relevant = without
        return {
            "detecting_pair": [left, right],
            "obstruction": [[j for j in range(sites) if mask & (1 << j)]
                            for mask in relevant],
        }
    return None


def exhaustive(sites, marked, masks):
    bits = normalize(sites, marked, masks)
    full = (1 << sites) - 1
    for size in range(3, len(bits) + 1):
        for family in combinations(bits, size):
            marked_count = sum(bool(mask & (1 << marked)) for mask in family)
            if not 2 <= marked_count < size or common_sites(family, full):
                continue
            if all(common_sites(family[:i] + family[i+1:], full) for i in range(size)):
                return True
    return False


def self_test():
    rng = random.Random(12626)
    accepted = rejected = 0
    for sites in range(3, 9):
        population = range(1, (1 << sites) - 1)
        for _ in range(350):
            raw = rng.sample(population, rng.randint(3, min(9, len(population))))
            masks = [[j for j in range(sites) if bits & (1 << j)] for bits in raw]
            mark = rng.randrange(sites)
            result = find_obstruction(sites, mark, masks)
            if bool(result) != exhaustive(sites, mark, masks):
                raise ArithmeticError("Pair scan differs from exhaustive search")
            if result is None:
                accepted += 1
                continue
            rejected += 1
            evidence = [set(mask) for mask in result["obstruction"]]
            count = sum(mark in mask for mask in evidence)
            if not (2 <= count < len(evidence) and not set.intersection(*evidence)):
                raise ArithmeticError("Invalid empty intersection")
            for i in range(len(evidence)):
                remaining = evidence[:i] + evidence[i+1:]
                if not set.intersection(*remaining):
                    raise ArithmeticError("Certificate is not minimal")
    print(f"{accepted + rejected} pair scans matched exhaustive search "
          f"({accepted} accepted, {rejected} obstructed)")

    masks = [(0, 2, 3, 4), (1, 3, 4), (1, 2, 4), (1, 2, 3)]
    if find_obstruction(5, 0, masks) or not find_obstruction(5, 1, masks):
        raise ArithmeticError("Worked marked-site comparison differs")
    nonnested = [(0, 1, 3), (0, 2, 3), (1, 2, 3), (1, 4)]
    if find_obstruction(5, 0, nonnested):
        raise ArithmeticError("Nonnested case should pass")
    print("Both worked mask families passed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        self_test()
    elif len(sys.argv) == 2:
        config = json.loads(Path(sys.argv[1]).read_text())
        result = find_obstruction(config["sites"], config["marked"], config["masks"])
        print(json.dumps({"product_dominates": result is None, "certificate": result}, indent=2))
    else:
        raise SystemExit("Usage: python3 masks.py [configuration.json]")
