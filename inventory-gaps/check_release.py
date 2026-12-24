"""Compare the user-facing API with exhaustive paths and selections."""
# SPDX-License-Identifier: MIT
from collections import defaultdict
from itertools import combinations
from random import Random
from check_drawdown import paths,largest_loss
from inventory import bounds,trajectory
from choose import select
from sampling import error_bound, smallest_plan, worst_history


def check():
    rng = Random(7246)
    classes = selectors = samplers = 0
    for _ in range(160):
        limit = rng.randint(1,4)
        n = rng.randint(1,7)
        up = [rng.randint(0,3) for _ in range(n-1)]
        down = [rng.randint(0,3) for _ in range(n-1)]
        realized = list(paths(limit,up,down))
        selected = [i for i in range(n) if rng.randrange(2)]
        observed = defaultdict(list)
        for h in realized:
            observed[tuple(h[i] for i in selected)].append(h)
        for vals,histories in observed.items():
            pins = dict(zip(selected,vals,strict=True))
            expected = [largest_loss(h) for h in histories]
            assert set(expected)==set(range(min(expected),max(expected)+1))
            result = bounds(limit,up,down,pins)
            assert result.least==min(expected) and result.greatest==max(expected)
            for maximize in False,True:
                proposed = tuple(trajectory(limit,up,down,pins,maximize))
                assert proposed in histories
                assert largest_loss(proposed)==(result.greatest if maximize else result.least)
            classes += 1
        if n<2:
            continue
        history = rng.choice(realized)
        ceiling = rng.randint(0,limit)
        feasible = []
        for count in range(n-1):
            for mid in combinations(range(1,n-1),count):
                keep = (0,*mid,n-1)
                possible = [h for h in realized if all(h[i]==history[i] for i in keep)]
                if max(map(largest_loss,possible))<=ceiling:
                    feasible.append(keep)
        best = select(limit,up,down,history,ceiling)
        assert bool(best)==bool(feasible)
        if best:
            assert best in feasible and len(best)==min(map(len,feasible))
        selectors += 1
        rise,fall = rng.randrange(4),rng.randrange(4)
        schedule = smallest_plan(n-1,limit,rise,fall,ceiling)
        candidate = worst_history(schedule.ticks,limit,rise,fall)
        assert max(candidate)<=limit and min(candidate)>=0
        assert all(-fall<=b-a<=rise for a,b in zip(candidate,candidate[1:]))
        error = largest_loss(candidate)-largest_loss([candidate[i] for i in schedule.ticks])
        assert error==schedule.proven_error==error_bound(schedule.ticks,limit,rise,fall)<=ceiling
        samplers += 1
    print(classes,"envelope checks",selectors,"data-aware selection checks",samplers,"minimax witnesses")


if __name__ == "__main__":
    check()
