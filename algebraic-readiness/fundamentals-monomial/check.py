# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product
from random import Random
from functools import reduce
from operator import and_
import json
from monomial import frontier,witness,downsets,add_row

def direct(parents,rows):
    n=len(parents); good=[]
    for bits in product((0,1),repeat=n):
        if any(bits[i] and not all(bits[j] for j in p) for i,p in enumerate(parents)):continue
        if any(not any(bits[e] for e in row) for row in rows):continue
        good.append(sum(b<<i for i,b in enumerate(bits)))
    mins={h for h in good if not any(g!=h and g&h==g for g in good)}
    return good,mins

def test():
    rng=Random(3012026); models=coefficients=local=incremental=0
    for _ in range(1200):
        n=rng.randrange(0,10); parents=[frozenset(j for j in range(i) if rng.random()<.24) for i in range(n)]
        rows=[frozenset(j for j in range(n) if rng.random()<.28) for k in range(rng.randrange(0,9))]
        good,mins=direct(parents,rows); gens,peak=frontier(parents,rows)
        assert set(gens)==mins
        for h in range(1<<n):
            # Membership in the monomial ideal exactly for ideal event supports;
            # compare only predecessor-closed supports.
            if any(h>>i&1 and any(not h>>j&1 for j in p) for i,p in enumerate(parents)):continue
            assert (any(g&h==g for g in gens))==(h in good)
            assert (witness(h,parents,rows) is not None)==(h in mins)
            coefficients+=1
        for h in gens:
            c=witness(h,parents,rows);assert c is not None;local+=len(c)
        if good:
            assert reduce(and_,good)==reduce(and_,gens)
            core=reduce(and_,good)
            assert (core in good)==(len(gens)==1)
        dd=downsets(parents); g=(0,)
        for k,r in enumerate(rows):
            g=add_row(g,r,dd); assert set(g)==direct(parents,rows[:k+1])[1]
            incremental+=1
        models+=1
    # Nonprincipal hard row, then one forced event; empty hard row kills all.
    assert frontier([(),()],[{0,1}])[0]==(1,2)
    assert frontier([(),()],[{0,1},{0}])[0]==(1,)
    assert frontier([(),()],[set()])[0]==()
    return {'models':models,'ideal_membership_and_minimality_checks':coefficients,
            'maximal_event_receipt_witnesses':local,'incremental_rows':incremental,'explicit_controls':3,
            'seed':3012026}
if __name__=='__main__':print(json.dumps(test(),indent=2))
