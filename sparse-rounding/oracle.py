# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent causal inventory LP/MILP and small-tree integer enumerator."""

from dataclasses import dataclass
from fractions import Fraction
from typing import Hashable

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_array


@dataclass(frozen=True)
class Slot:
    demand: int
    notice: Hashable
    receipt: tuple
    upper: tuple | None = None
    lower: tuple | None = None


@dataclass(frozen=True)
class Model:
    paths: tuple
    routes: int
    link_routes: tuple
    capacity: tuple
    initial: tuple
    floor: tuple


def observations(path):
    return tuple((slot.demand, slot.notice, slot.upper, slot.lower) for slot in path)


def replay(model, policy):
    """Check supplied splits and all physical stocks with exact arithmetic."""
    for path in model.paths:
        inventory = model.initial
        obs = observations(path)
        for end, slot in enumerate(path, 1):
            allocation = policy[obs[:end]]
            upper = slot.upper or (slot.demand,) * model.routes
            if sum(allocation) != slot.demand or any(
                not minimum <= take <= limit for take, limit, minimum in zip(
                    allocation, upper, slot.lower or (0,) * model.routes)
            ):
                return False
            inventory = tuple(
                min(cap, previous + receipt) - sum(allocation[j] for j in members)
                for cap, previous, receipt, members in zip(
                    model.capacity, inventory, slot.receipt, model.link_routes
                )
            )
            if any(value < floor for value, floor in zip(inventory, model.floor)):
                return False
    return True


def solve(model, *, integer=False):
    """Return a verified split for each observed prefix, or None if infeasible.

    Each scenario has distinct auxiliary stock coordinates. Equal observations
    share exactly their route splits. Auxiliary stocks have both opening upper
    bounds and a floor. The maximal-stock recurrence dominates any such stocks.
    Only splits require integrality in the integer oracle.
    """
    prefixes = {}
    for path in model.paths:
        obs = observations(path)
        for end in range(1, len(path) + 1):
            prefixes.setdefault(obs[:end], len(prefixes))

    routes, links = model.routes, len(model.capacity)
    split_size = len(prefixes) * routes
    stock_size = sum(len(path) * links for path in model.paths)
    size = split_size + stock_size
    lower = [0] * split_size + list(model.floor) * (stock_size // links)
    upper = [np.inf] * size
    inequality_rows = []
    inequality_cols = []
    inequality_vals = []
    inequality_rhs = []
    equality_rhs = []

    def require(terms, rhs):
        for index, coefficient in terms:
            inequality_rows.append(len(inequality_rhs))
            inequality_cols.append(index)
            inequality_vals.append(coefficient)
        inequality_rhs.append(rhs)

    for key, number in prefixes.items():
        demand, _, limits, minima = key[-1]
        equality_rhs.append(demand)
        for route, limit in enumerate(limits or (demand,) * routes):
            upper[number * routes + route] = limit
            lower[number * routes + route] = (minima or (0,) * routes)[route]

    stock_begin = split_size
    for path in model.paths:
        obs = observations(path)
        for end, slot in enumerate(path, 1):
            split_begin = prefixes[obs[:end]] * routes
            for link, members in enumerate(model.link_routes):
                stock = stock_begin + link
                terms = [(stock, 1)] + [(split_begin + route, 1) for route in members]
                require(terms, model.capacity[link])
                if end == 1:
                    require(terms, model.initial[link] + slot.receipt[link])
                else:
                    require(terms + [(stock - links, -1)], slot.receipt[link])
            stock_begin += links

    a_ub = coo_array(
        (inequality_vals, (inequality_rows, inequality_cols)),
        shape=(len(inequality_rhs), size),
        dtype=float,
    ).tocsc()
    a_eq = coo_array(
        (np.ones(split_size), (np.repeat(np.arange(len(prefixes)), routes), np.arange(split_size))),
        shape=(len(prefixes), size),
    ).tocsc()
    if integer:
        result = milp(
            np.zeros(size),
            integrality=[1] * split_size + [0] * stock_size,
            bounds=Bounds(lower, upper),
            constraints=[
                LinearConstraint(a_eq, equality_rhs, equality_rhs),
                LinearConstraint(a_ub, -np.inf, inequality_rhs),
            ],
        )
    else:
        result = linprog(
            np.zeros(size),
            A_ub=a_ub,
            b_ub=inequality_rhs,
            A_eq=a_eq,
            b_eq=equality_rhs,
            bounds=list(zip(lower, upper)),
            method="highs",
        )
    if result.status == 2:
        return None
    if result.status != 0:
        raise RuntimeError(result.message)
    convert = round if integer else lambda value: Fraction(float(value)).limit_denominator(100_000)
    policy = {
        key: tuple(convert(value) for value in result.x[index * routes : (index + 1) * routes])
        for key, index in prefixes.items()
    }
    if not replay(model, policy):
        raise ArithmeticError("Floating solver result did not yield exact rational feasibility")
    return policy


def splits(demand, limits):
    if len(limits) == 1:
        if 0 <= demand <= limits[0]:
            yield (demand,)
        return
    for value in range(min(demand, limits[0]) + 1):
        for suffix in splits(demand - value, limits[1:]):
            yield (value,) + suffix


def enumerate_integer(model):
    """Independent integer decision search with direct saturation and pruning."""
    physical = tuple((path, model.initial) for path in model.paths)

    def visit(states):
        groups = {}
        for path, previous in states:
            if path:
                obs = observations(path)[0]
                groups.setdefault(obs, []).append((path, previous))

        def feasible_group(key, branches):
            demand, _, limits, minima = key
            for split in splits(demand, limits or (demand,) * model.routes):
                if any(x < l for x,l in zip(split, minima or (0,) * model.routes)):
                    continue
                debit = tuple(sum(split[j] for j in members) for members in model.link_routes)
                continuation = []
                for path, previous in branches:
                    post = tuple(
                        min(cap, stock + receipt) - used
                        for cap, stock, receipt, used in zip(
                            model.capacity, previous, path[0].receipt, debit
                        )
                    )
                    if any(stock < floor for stock, floor in zip(post, model.floor)):
                        break
                    continuation.append((path[1:], post))
                else:
                    if visit(continuation):
                        return True
            return False

        return all(feasible_group(key, branches) for key, branches in groups.items())

    return visit(physical)


