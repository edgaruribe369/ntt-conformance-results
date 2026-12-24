# SPDX-License-Identifier: MIT
"""Sparse exact MILP formulation of the robust laminar reserve constraints.

The solver's numerical answer is checked using integer arithmetic. SciPy/HiGHS
is a reference optimizer, not a cryptographic component.
"""
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix
from reserve import check_reserve


class Model:
    def __init__(self, caps):
        self.upper = list(map(float, caps))
        self.integer = [1] * len(caps)
        self.rows = []
        self.lower = []

    def var(self):
        i = len(self.upper)
        self.upper.append(np.inf)
        self.integer.append(0)
        return i

    def ge(self, entries, lower):
        self.rows.append(entries)
        self.lower.append(lower)

    def solve(self, time_limit):
        rid, cid, val = [], [], []
        for k, entries in enumerate(self.rows):
            for j, value in entries.items():
                if value:
                    rid.append(k)
                    cid.append(j)
                    val.append(value)
        a = coo_matrix((val, (rid, cid)), shape=(len(self.rows), len(self.upper))).tocsc()
        c = np.array(self.integer, dtype=float)
        return milp(c, integrality=np.array(self.integer),
                    bounds=Bounds(0.0, self.upper),
                    constraints=LinearConstraint(a, self.lower, np.inf),
                    options={"mip_rel_gap": 0.0, "time_limit": time_limit})


def compact_model(initial, caps, h, sites, reqs, f, g):
    n = len(initial)
    if not n or len(caps) != n or len(sites) != n or h <= 0 or min(f, g) < 0:
        raise ValueError("invalid lengths or parameters")
    if any(x < 0 for x in initial + caps):
        raise ValueError("negative capacity")
    m = Model(caps)
    # Each requirement is a cumulative demand confined to a member set.
    # The operational interpretation assumes these sets are laminar.
    for inds, demand in reqs:
        ids = tuple(inds)
        if len(set(ids)) != len(ids) or demand < 0 or any(i < 0 or i >= n for i in ids):
            raise ValueError("invalid requirement")
        if not demand:
            continue
        groups = {}
        for i in ids:
            groups.setdefault(sites[i], []).append(i)
        amax, bmax = min(f, len(groups)), min(g, len(ids))
        prev = None
        for group in groups.values():
            # u_k >= top-k loss via the cardinality-budget threshold identity.
            losses = [None]
            for k in range(1, min(bmax, len(group)) + 1):
                theta, loss = m.var(), m.var()
                excess = [m.var() for _ in group]
                for j, e in zip(group, excess):
                    m.ge({e: 1, theta: 1, j: -h}, initial[j])
                row = {loss: 1, theta: -k}
                row.update({e: -1 for e in excess})
                m.ge(row, 0)
                losses.append(loss)
            new = [[m.var() for _ in range(bmax + 1)] for _ in range(amax + 1)]
            baseline = sum(initial[i] for i in group)
            for a in range(amax + 1):
                for b in range(bmax + 1):
                    for k in range(min(b, len(group)) + 1):
                        row = {new[a][b]: 1}
                        if prev is not None:
                            row[prev[a][b - k]] = -1
                        if k:
                            row[losses[k]] = -1
                        m.ge(row, 0)
                    if a:
                        row = {new[a][b]: 1}
                        if prev is not None:
                            row[prev[a - 1][b]] = -1
                        row.update({i: -h for i in group})
                        m.ge(row, baseline)
            prev = new
        # No modules for positive demand gives an impossible constant row.
        row = {i: h for i in ids}
        if prev is not None:
            row[prev[amax][bmax]] = -1
        m.ge(row, demand - sum(initial[i] for i in ids))
    return m


def solve_compact(initial, caps, h, sites, reqs, f, g, time_limit=15):
    model = compact_model(initial, caps, h, sites, reqs, f, g)
    result = model.solve(time_limit)
    if result.status == 2:
        return None, result, (len(model.upper), len(model.rows))
    if result.status != 0 or result.x is None or getattr(result, "mip_gap", 0) > 1e-7:
        raise RuntimeError(f"solver did not certify optimum: {result.message}")
    x = [int(round(a)) for a in result.x[:len(initial)]]
    if not all(0 <= a <= u for a, u in zip(x, caps)):
        raise AssertionError("integer certificate violates caps")
    if not check_reserve(initial, x, h, sites, reqs, f, g):
        raise AssertionError("integer certificate violates robust requirement")
    return x, result, (len(model.upper), len(model.rows))
