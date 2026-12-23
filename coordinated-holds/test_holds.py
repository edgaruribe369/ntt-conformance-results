# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Direct integer-time search over all tuples, with no greedy pruning."""
from functools import lru_cache
from itertools import product,combinations_with_replacement
from random import Random
from holds import match,minimum,uniform


def optimum(streams,spacing,fifo=False):
    if any(not s for s in streams):
        return 0
    first=min(a for s in streams for a,b in s)
    last=max(b for s in streams for a,b in s)
    @lru_cache(None)
    def go(t,remaining):
        if t>last or 0 in remaining:
            return 0
        best=go(t+1,remaining)
        options=[[1<<i for i,(a,b) in enumerate(s) if a<=t<=b and ((mask>>i)&1)]
                 for s,mask in zip(streams,remaining)]
        for selected in product(*options):
            masks=tuple((x & ~(2*y-1)) if fifo else x-y for x,y in zip(remaining,selected))
            best=max(best,1+go(t+spacing,masks))
        return best
    return go(first,tuple((1<<len(r))-1 for r in streams))


def verify(data,spacing):
    data=[sorted(row) for row in data]
    proper=all(b<=d for row in data for (a,b),(c,d) in zip(row,row[1:]))
    if not proper:
        try:
            match(data,spacing)
            raise ArithmeticError('should require explicit order')
        except ValueError:
            pass
    truth=optimum(data,spacing,not proper)
    out=match(data,spacing,not proper)
    if len(out)!=truth or any(b-a<spacing for (a,_),(b,_) in zip(out,out[1:])):
        raise ArithmeticError((truth,out,data,spacing))
    for j,stream in enumerate(data):
        if len({idx[j] for _,idx in out})!=truth:
            raise ArithmeticError('reuse')
        for t,idx in out:
            a,b=stream[idx[j]]
            if not a<=t<=b:
                raise ArithmeticError('availability')
    return int(proper)


if __name__=='__main__':
    catalog=list(combinations_with_replacement(range(4),2))
    pairs=list(combinations_with_replacement(catalog,2))
    n=ordered=0
    for streams in product(pairs,repeat=2):
        for gap in [0,1,2]:
            ordered+=verify(streams,gap)
            n+=1
    print(n,'exhaustive two-stream cases, of which',ordered,'have ordered expiries')
    counter=(((0,1),(0,3)),((0,3),(1,1)))
    if (optimum(counter,2),optimum(counter,2,True))!=(2,1):
        raise ArithmeticError('boundary example')
    random=Random(13086)
    for _ in range(500):
        streams=[[tuple(sorted((random.randrange(6),random.randrange(6))))
                  for k in range(random.randrange(1,4))] for j in range(3)]
        verify(streams,random.randrange(4))
    print('500 seeded three-stream schedules')
    for _ in range(200):
        stamps=[sorted(random.randrange(6) for k in range(random.randrange(4))) for j in range(3)]
        spacing=random.randrange(1,4)
        dur=random.randrange(3)
        values=[]
        for hold in range(8):
            windows=[[(t,min(t+hold,7)-dur) for t in stream if t+dur<=min(t+hold,7)]
                     for stream in stamps]
            count=optimum(windows,spacing)
            if uniform(stamps,hold,dur,spacing,7)!=count:
                raise ArithmeticError('fixed lifetime')
            values.append(count)
        for q in range(5):
            expected=next((i for i,n in enumerate(values) if n>=q),None)
            if minimum(stamps,q,dur,spacing,7)!=expected:
                raise ArithmeticError('inverse')
    print('1600 common-lifetime and 1000 inverse cases')

    # Enumerate independent endpoint realizations for each record in the
    # closed one-tick release bands. Integer starts suffice for this check.
    for _ in range(300):
        stamps=[sorted(random.sample(range(6),2)) for j in range(2)]
        duration=random.randrange(1,3)
        hold=random.randrange(duration,6)
        spacing=random.randrange(4)
        admissible=[]
        maxima=[]
        for delta in product([0,1],repeat=4):
            windows=[[(t+delta[2*j+i],min(7,t+delta[2*j+i]+hold)-duration)
                      for i,t in enumerate(row)] for j,row in enumerate(stamps)]
            maxima.append(optimum(windows,spacing))
            admissible.append(windows)
        fixed=[[(max(w[j][i][0] for w in admissible),min(w[j][i][1] for w in admissible))
                for i in range(2)] for j in range(2)]
        if (optimum(fixed,spacing)!=uniform(stamps,hold-1,duration,spacing,6)
                or max(maxima)!=uniform(stamps,hold+1,duration,spacing,7)):
            raise ArithmeticError("precision")
    print('300 precision checks using 4800 endpoint assignments')
