"""Check mixed-type inverse thresholds by enumerating schedules explicitly."""
# SPDX-License-Identifier: MIT
from itertools import permutations,product
from random import Random
from resume import Chain, Window


def main():
    rng = Random(9221021)
    checked = 0
    for _ in range(200):
        chain = Chain([rng.randint(2,8) for i in range(rng.randint(1,5))])
        cache = rng.randrange(6)
        group = tuple((Window(rng.randrange(8),rng.randrange(3),10),
                       Window(rng.randrange(2),1,10,1,bool(rng.randrange(2))))
                      for _ in range(3))
        counts = tuple(rng.randrange(3) for _ in group)
        budget = rng.randrange(3)
        type_ids = tuple(i for i,count in enumerate(counts) for _ in range(count))
        calendars = set(permutations(type_ids))
        candidate = chain.all_order_threshold(group,counts,budget,cache)
        states = [x for x in range(chain.ends[-1]+1) if x==chain.floor(x,cache)]
        worst = {x:chain.ends[-1] for x in states}
        for schedule in calendars:
            for modes in product(*(group[i] for i in schedule)):
                if sum(w.cost for w in modes)>budget:
                    continue
                for x in states:
                    end = x
                    for w in modes:
                        end = chain.advance(end,w,cache)
                    worst[x] = min(worst[x],end)
        for x in states:
            assert (x>=candidate)==(worst[x]==chain.ends[-1])
            checked += 1
    print(checked,"checks over all interleavings and mode selections")


if __name__ == "__main__":
    main()
