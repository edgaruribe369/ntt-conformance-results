"""Finite byte-state oracle for the bounded TUF prefix model."""
# SPDX-License-Identifier: MIT
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import accumulate, combinations, product
from random import Random


@dataclass(frozen=True)
class Contact:
    bytes: int
    attempts: int
    length_limit: int
    cost: int = 0
    reset_prefix: bool = False


class Model:
    def __init__(self, files, cache):
        assert all(i > 0 for i in files)
        assert cache >= 0
        self.files = tuple(files)
        self.boundaries = tuple(accumulate(self.files, initial=0))
        self.size = self.boundaries[-1]
        self.cache = cache

    def completed(self, progress):
        return bisect_right(self.boundaries, progress) - 1

    def round_down(self, raw):
        return min(raw, self.boundaries[self.completed(raw)] + self.cache)

    def round_up(self, raw):
        if self.round_down(raw) == raw:
            return raw
        return self.boundaries[self.completed(raw)+1]

    def step(self, start, mode):
        current = self.completed(start)
        if mode.reset_prefix:
            start = self.boundaries[current]
        end = min(current + mode.attempts, len(self.files))
        for stage in range(current,end):
            if self.files[stage] > mode.length_limit:
                end = stage
                break
        return max(start, self.round_down(min(start + mode.bytes, self.boundaries[end])))

    def inverse(self, target, mode):
        last_touched = bisect_left(self.boundaries, target)
        completed_needed = max(
            0,
            last_touched-mode.attempts,
            max((v for v, size in enumerate(self.files[:last_touched],1)
                 if size>mode.length_limit), default=0))
        prefix = min(target, self.round_up(max(self.boundaries[completed_needed],
                                               target-mode.bytes)))
        if mode.reset_prefix:
            return self.boundaries[bisect_left(self.boundaries,prefix)]
        return prefix

    def table(self, calendar, budget, target):
        result = [[target]*(budget+1) for _ in range(len(calendar)+1)]
        for row in range(len(calendar)-1,-1,-1):
            for remaining in range(budget+1):
                result[row][remaining] = max(
                    self.inverse(result[row+1][remaining-mode.cost],mode)
                    for mode in calendar[row] if mode.cost <= remaining)
        return result

    def witness(self, calendar, budget, start, target):
        table = self.table(calendar,budget,target)
        if start>=table[0][budget]:
            return None
        schedule=[]
        states=[start]
        for i,choices in enumerate(calendar):
            for mode in choices:
                if mode.cost>budget:
                    continue
                after=self.step(start,mode)
                if after<table[i+1][budget-mode.cost]:
                    schedule.append(mode)
                    states.append(after)
                    start=after
                    budget-=mode.cost
                    break
            else:
                raise AssertionError("no failing continuation")
        return schedule,states

    def oracle_step(self, state, mode):
        # Walk byte by byte and consider every permissible early stop and retained
        # prefix. Complete authorized file downloads advance the persistent version.
        v, partial = state
        if mode.reset_prefix:
            partial = 0
        result = set()
        files_finished = 0
        for downloaded in range(mode.bytes+1):
            for keep in range(min(partial,self.cache)+1):
                result.add((v,keep))
            if downloaded==mode.bytes or v==len(self.files):
                break
            if files_finished>=mode.attempts or self.files[v]>mode.length_limit:
                break
            partial += 1
            if partial==self.files[v]:
                files_finished += 1
                v += 1
                partial = 0
        return result

    def oracle_progress(self, state):
        version, prefix = state
        return self.boundaries[version] + prefix

    def oracle(self, start, sequence):
        version=self.completed(start)
        states={(version,start-self.boundaries[version])}
        for mode in sequence:
            states={candidate for state in states for candidate in self.oracle_step(state,mode)}
        return max(map(self.oracle_progress,states))


def check_random():
    rng=Random(602434)
    count=0
    for _ in range(700):
        files=[rng.randint(1,7) for _ in range(rng.randrange(6))]
        model=Model(files, rng.randint(0,7))
        domain=[x for x in range(model.size+1) if model.round_down(x)==x]
        cal=[tuple(Contact(rng.randrange(17),rng.randrange(4),rng.randrange(8), cost, rng.choice((False,True)))
                   for cost in range(rng.randint(1,3))) for _ in range(rng.randrange(5))]
        budget=rng.randrange(5)
        schedules=[sequence for sequence in product(*cal) if sum(m.cost for m in sequence)<=budget]
        worst={x:min(model.oracle(x,s) for s in schedules) for x in domain}
        for modes in cal:
            for mode in modes:
                predicted=[model.step(x,mode) for x in domain]
                assert predicted==sorted(predicted)
                for x,endpoint in zip(domain,predicted):
                    assert endpoint==model.oracle(x,[mode])
                    for y in domain:
                        assert (endpoint>=y)==(x>=model.inverse(y,mode))
        for target in domain:
            table=model.table(cal,budget,target)
            for x in domain:
                should_pass=worst[x]>=target
                assert should_pass==(x>=table[0][budget])
                witness=model.witness(cal,budget,x,target)
                assert should_pass==(witness is None)
                if not should_pass:
                    schedule,trace=witness
                    assert tuple(schedule) in schedules
                    assert model.oracle(x,schedule)==trace[-1]<target
                count+=1
    return count


def min_cache(files, counts, lost=0, clears=False, width=512000,count_cap=32):
    calendar=[(Contact(b,count_cap,width),Contact(0,0,width,1,clears)) for b in counts]
    a,b=0,max(files,default=1)-1
    if Model(files,b).table(calendar,lost,sum(files))[0][lost]>0:
        return None
    while a<b:
        middle=(a+b)//2
        if Model(files,middle).table(calendar,lost,sum(files))[0][lost]==0:
            b=middle
        else:
            a=middle+1
    return a


if __name__=="__main__":
    print(check_random(),"independent oracle certificates checked")
