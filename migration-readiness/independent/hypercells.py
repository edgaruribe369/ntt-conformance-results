# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Finite workflow contracts: arbitrary tuples of distinct component stages."""
from order import Rollout


class HyperRollout(Rollout):
    """A forbidden cell is tuple ((component,stage),...) with no duplicate
    components. It is not inferred from pair data; supplied workflow policy.
    """
    def __init__(self,stages,forbidden,base=(),durations=None):
        super().__init__(stages,(),base,durations)
        self.forbidden=tuple(sorted(set(tuple(sorted(c)) for c in forbidden)))
        for cell in self.forbidden:
            if not cell or len({i for i,a in cell})!=len(cell) or any(
                not (0<=i<len(stages) and 0<=a<stages[i]) for i,a in cell):
                raise ValueError('nonempty cell of distinct valid component stages required')
        self.clauses=tuple(self.orientations(c) for c in self.forbidden)

    def orientations(self,cell):
        return tuple((self.event_id[(i,a+1)],self.event_id[(j,b)])
                     for i,a in cell for j,b in cell
                     if i!=j and a+1<self.stages[i] and b>0)
