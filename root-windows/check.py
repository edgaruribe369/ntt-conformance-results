"""Compare the certificates to exhaustive attainable states."""
# SPDX-License-Identifier: MIT
from itertools import product
from random import Random
from windows import Chain, Window


def endpoints(sizes, start, mode):
    """Enumerate every legal prefix, including choosing to stop early."""
    used = 0
    yield start
    for end, size in enumerate(sizes[start:], start+1):
        used += size
        if size > mode.file_limit or used > mode.payload or end-start > mode.rotations:
            break
        yield end


def attainable(sizes, scenario, start):
    states = {start}
    for mode in scenario:
        states = {end for root in states for end in endpoints(sizes,root,mode)}
    return states


def main():
    random = Random(8170)
    certificate_count = 0
    for _ in range(1200):
        sizes = [random.randint(1,20) for i in range(random.randint(0,7))]
        chain = Chain(sizes)
        cal = [tuple(
            Window(random.randint(0,45),random.randint(0,5),random.randint(2,25),cost)
            for cost in range(random.randint(1,4)))
            for t in range(random.randint(0,5))]
        budget = random.randint(0,5)
        admissible = [s for s in product(*cal) if sum(m.cost for m in s) <= budget]
        for modes in cal:
            for mode in modes:
                for start in range(len(sizes)+1):
                    max_end = max(endpoints(sizes,start,mode))
                    assert chain.advance(start,mode) == max_end
                    for target in range(len(sizes)+1):
                        assert (chain.preimage(target,mode) <= start) == (max_end >= target)
        outcomes = [min(max(attainable(sizes,s,start)) for s in admissible)
                    for start in range(len(sizes)+1)]
        for target in range(len(sizes)+1):
            need = chain.requirements(cal,budget,target)[0][budget]
            for start, end in enumerate(outcomes):
                assert (start >= need) == (end >= target)
                witness = chain.witness(cal,budget,start,target)
                if end >= target:
                    assert witness is None
                else:
                    scenario, trace = witness
                    assert tuple(scenario) in admissible
                    assert max(attainable(sizes,scenario,start)) == trace[-1] < target
                certificate_count += 1
    print(f"{certificate_count} calendar certificates compared to exhaustive schedules")


if __name__ == "__main__":
    main()
