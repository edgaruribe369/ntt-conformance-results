"""Check the research implementation against an independent byte-level oracle."""
# SPDX-License-Identifier: MIT
from itertools import product
from random import Random

from independent_check import Contact, Model
from resume import Chain, Window


def main():
    rng=Random(787172)
    tested=0
    for _ in range(350):
        sizes=[rng.randint(1,9) for _ in range(rng.randrange(1,6))]
        chain=Chain(sizes)
        cache=rng.randrange(10)
        model=Model(sizes,cache)
        available=[x for x in range(model.size+1) if model.round_down(x)==x]
        a=[[Window(rng.randrange(22),rng.randrange(4),rng.randrange(10),i, bool(rng.randrange(2)))
            for i in range(rng.randrange(1,4))] for _ in range(rng.randrange(5))]
        b=[[Contact(w.payload,w.rotations,w.file_cap,w.cost,w.reset) for w in row] for row in a]
        cost=rng.randrange(5)
        schedules=[cal for cal in product(*b) if sum(m.cost for m in cal)<=cost]
        for modes, oracle_modes in zip(a,b):
            for w,o in zip(modes,oracle_modes):
                for x in available:
                    assert chain.advance(x,w,cache)==model.oracle(x,[o])
                    for y in available:
                        assert chain.preimage(y,w,cache)==model.inverse(y,o)
        worst={x:min(model.oracle(x,s) for s in schedules) for x in available}
        for y in range(model.size+1):
            lower=chain.thresholds(a,cost,cache,y)[0][cost]
            for x in available:
                assert (x>=lower)==(worst[x]>=y)
                w=chain.failure(a,cost,cache,x,y)
                if w is None:
                    assert worst[x]>=y
                else:
                    fail_schedule=[Contact(m.payload,m.rotations,m.file_cap,m.cost,m.reset) for m in w[0]]
                    assert tuple(fail_schedule) in schedules
                    assert model.oracle(x,fail_schedule)==w[1][-1]<y
                tested+=1
        k=chain.minimum_cache(a,cost)
        assert k is None or chain.thresholds(a,cost,k)[0][cost]==0
        assert k is None or k==0 or chain.thresholds(a,cost,k-1)[0][cost]>0
        assert k is not None or chain.thresholds(a,cost,max(sizes)-1)[0][cost]>0
    print(tested,"cross-implementation certificate checks")


if __name__=='__main__':
    main()
