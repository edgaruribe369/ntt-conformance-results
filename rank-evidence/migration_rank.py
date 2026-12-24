# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact prime-field evidence spaces on finite prerequisite orders."""

from dataclasses import dataclass
from itertools import combinations
from math import isqrt


@dataclass(frozen=True)
class Field:
    q: int
    dimension: int

    def __post_init__(self):
        if type(self.q) is not int or not 2 <= self.q < 2**31:
            raise ValueError("unsupported modulus")
        if any(self.q % d == 0 for d in range(2, isqrt(self.q) + 1)):
            raise ValueError("modulus must be prime")
        if type(self.dimension) is not int or self.dimension < 0:
            raise ValueError("invalid dimension")

    def reduce(self, entries, basis):
        row = tuple(entries)
        if len(row) != self.dimension or any(type(x) is not int for x in row):
            raise ValueError("invalid row")
        row = tuple(x % self.q for x in row)
        for pivot, direction in basis:
            scale = row[pivot]
            if scale:
                row = tuple((x - scale * y) % self.q for x, y in zip(row, direction))
        return row

    def basis(self, rows):
        result = []
        for row in rows:
            row = self.reduce(row, result)
            pivot = next((i for i, x in enumerate(row) if x), None)
            if pivot is None:
                continue
            scale = pow(row[pivot], -1, self.q)
            normalized = tuple(x * scale % self.q for x in row)
            result = [
                (index, tuple((x - vec[pivot] * y) % self.q for x, y in zip(vec, normalized)))
                for index, vec in result
            ]
            result.append((pivot, normalized))
            result.sort()
        return tuple(result)

    def witness(self, basis, target):
        """Find a vector annihilating the basis but not the target."""
        missing = self.reduce(target, basis)
        free = next((i for i, x in enumerate(missing) if x), None)
        if free is None:
            return None
        answer = [0] * self.dimension
        answer[free] = 1
        for pivot, row in basis:
            answer[pivot] = -row[free] % self.q
        return tuple(answer)


@dataclass(frozen=True)
class Obligation:
    exits: frozenset
    rows: tuple


@dataclass(frozen=True)
class Compilation:
    constant: tuple
    singleton: tuple
    failure: dict | None


class Evidence:
    """Events are indexed in prerequisite-first topological order."""

    def __init__(self, field, parents, existing, obligations, forced=()):
        self.field = field
        self.parents = tuple(frozenset(p) for p in parents)
        down = []
        for event, prerequisites in enumerate(self.parents):
            if any(type(parent) is not int or not 0 <= parent < event for parent in prerequisites):
                raise ValueError("expected prerequisite-first order")
            inherited = frozenset().union(*(down[parent] for parent in prerequisites))
            down.append(inherited | {event})
        self.down = tuple(down)
        self.events = frozenset(range(len(self.parents)))
        self.forced = frozenset(forced)
        if not self.is_ideal(self.forced):
            raise ValueError("forced events must form an ideal")
        self.up = tuple(
            frozenset(event for event in self.events if prerequisite in self.down[event])
            for prerequisite in range(len(self.parents))
        )
        self.existing = self.field.basis(existing)
        self.obligations = tuple(
            Obligation(frozenset(obligation.exits), tuple(
                self.field.reduce(row, self.existing) for row in obligation.rows
            ))
            for obligation in obligations
        )
        if any(not self.valid_ids(ob.exits) for ob in self.obligations):
            raise ValueError("unknown exit event")

    def valid_ids(self, events):
        return all(type(event) is int and event in self.events for event in events)

    def is_ideal(self, gate):
        return self.valid_ids(gate) and all(self.down[event] <= gate for event in gate)

    def feasible(self, gate):
        return self.forced <= gate and self.is_ideal(gate)

    def space(self, gate):
        gate = frozenset(gate)
        if not self.feasible(gate):
            raise ValueError("gate must be an ideal containing the forced core")
        return self.field.basis(
            row for ob in self.obligations if ob.exits.isdisjoint(gate) for row in ob.rows
        )

    def maximal_avoiding(self, exits):
        return self.events.difference(*(self.up[exit] for exit in exits))

    def minimal_events(self, events):
        return sorted(event for event in events if (self.down[event] & events) == {event})

    def compile(self):
        """Classify exact representation by a constant and singleton exits."""
        constant = tuple(row for _, row in self.space(self.events))
        optional = self.events - self.forced
        singleton = tuple(
            tuple(row for _, row in self.space(self.events - self.up[event]))
            if event in optional else ()
            for event in range(len(self.events))
        )
        partial = Compilation(constant, singleton, None)
        for index, obligation in enumerate(self.obligations):
            if obligation.exits & self.forced:
                continue
            gate = self.maximal_avoiding(obligation.exits)
            candidate = self.compiled_space(gate, partial)
            lifted = self.field.basis(row for _, row in self.existing + candidate)
            for row in obligation.rows:
                witness = self.field.witness(lifted, row)
                if witness is not None:
                    return Compilation(constant, singleton, {
                        "gate": sorted(gate),
                        "obligation": index,
                        "target_row": row,
                        "dual_witness": witness,
                    })
        return partial

    def compiled_space(self, gate, compilation):
        gate = frozenset(gate)
        if not self.feasible(gate):
            raise ValueError("gate must be an ideal containing the forced core")
        if compilation.failure is not None:
            raise ValueError("compilation is inexact")
        rows = list(compilation.constant)
        for event in self.minimal_events(self.events - gate):
            rows.extend(compilation.singleton[event])
        return self.field.basis(rows)

    def negative_diamonds(self, ideals):
        for gate in ideals:
            gate = frozenset(gate)
            if not self.feasible(gate):
                raise ValueError("infeasible ideal")
            available = [
                event for event in sorted(self.events - gate)
                if self.parents[event] <= gate
            ]
            if len(available) < 2:
                continue
            ranks = {event: len(self.space(gate | {event})) for event in available}
            base_rank = len(self.space(gate))
            for left, right in combinations(available, 2):
                union_rank = len(self.space(gate | {left, right}))
                slack = ranks[left] + ranks[right] - base_rank - union_rank
                if slack < 0:
                    yield {"gate": sorted(gate), "events": [left, right], "slack": slack}
