# SPDX-License-Identifier: MIT
import random
from signals import (CA,Group,Landmark,active,caps,candidates,eligibility,
                     evaluate,hierarchy,optimize,safe_cutoff,wire_id,walk)
from oracle import brute,milp_oracle,cost,expanded_options


def small(seed,n):
    rng = random.Random(seed)
    now = rng.randint(1,5)
    cas = []
    for j in range(n):
        cap = rng.randint(-1,now)
        lms = []
        for a in range(now+1):
            if rng.random() < .65:
                e = a+rng.randint(1,7)
                w = rng.randrange(13)
                held = a<=cap and rng.random()<.80
                lms.append(Landmark(a,e,w,held))
        cas.append(CA(str(j),cap,tuple(lms)))
    return hierarchy(cas),now


def witnesses(root,now,frontier):
    for b,w in frontier.items():
        v,c,sel,base = w
        reward,actual,expanded,vec=evaluate(root,now,sel,base)
        assert reward==v and actual==c<=b
        assert int.from_bytes(vec[:2],'big')==c==len(vec)-2


def run():
    # IETF TA ID example bytes (contents and one-byte TLS length).
    assert wire_id((32473,1)).hex()=="0481fd5901"
    for t in [0,1,126,127,128,129,16382,16383,16384,16385,2**63,2**128]:
        assert len(wire_id((32473,10,1,1,t)))==cost((32473,10,1,1),t)
    # One missing non-expired old landmark blocks a newer available one.
    a=CA('a',129,(Landmark(127,200,10,False),Landmark(128,201,100,True)))
    assert safe_cutoff(a,130)==126
    # Expiry must be checked at evaluation now, not at chosen historical tick.
    a=CA('a',129,(Landmark(127,130,10,False),Landmark(128,201,100,True)))
    assert safe_cutoff(a,130)==129
    # A known single isolated new record does not establish earlier gaps.
    a=CA('a',127,(Landmark(128,201,100,True),))
    assert safe_cutoff(a,130)==127
    root=hierarchy([a])
    # Metadata completeness requires refusing a T outside the certified horizon.
    try:
        evaluate(root,130,((root.name,128),))
        raise AssertionError("incomplete T accepted")
    except ValueError:
        pass

    # Compare complete DP frontier with independent full product over all safe
    # ticks, not merely representatives, and witness every feasible budget.
    checked=products=feasible=0
    for seed in range(800):
        root,now=small(seed,1+(seed%3))
        f=optimize(root,now,30)
        ref,n,k=brute(root,now,30)
        assert {b:w[0] for b,w in f.items()}==ref,(seed,f,ref)
        witnesses(root,now,f)
        checked+=len(f);products+=n;feasible+=k
    print('small instances 800; frontier cells',checked,'full products',products,
          'budget-feasible combinations',feasible)

    # Check horizon boundary and base-128 price discontinuities on all budgets.
    for now in (127,128,129,16383,16384,16385):
        lms=(Landmark(0,now+4,10,True),Landmark(max(1,now-1),now+3,31,True),
             Landmark(now,now+1,120,True))
        root=hierarchy([CA('a',now,lms)])
        f=optimize(root,now,16); ref,_,_=brute(root,now,16)
        assert {b:w[0] for b,w in f.items()}==ref
    print('full-tick encoding boundary oracles 6')

    # Explicitly check safe cutoff is exact against all metadata-consistent
    # completions in a two-tick unknown suffix, including record at first
    # possible unseen tick and no unknown activation.
    rng=random.Random(812)
    checks=0
    for i in range(1000):
        now=rng.randint(2,10); cap=rng.randint(-1,now)
        lms=[]
        for a in range(cap+1):
            if rng.random()<.6:
                lms.append(Landmark(a,a+rng.randint(1,12),0,rng.random()<.7))
        ca=CA('a',cap,tuple(lms))
        for t in range(now+1):
            explicit=(t<=cap and not any(l.activation<=t<=now<l.expiry and
                                         not l.held for l in lms))
            assert explicit==(t<=safe_cutoff(ca,now))
            checks+=1
    print('explicit horizon and current-expiry checks',checks)

    # Independent MILP coverage model, exact integrality and full expansion.
    tests=0
    for i in range(72):
        root,now=small(i+224,3+(i%2))
        f=optimize(root,now,32)
        for b in [7,8,15,18,24,32]:
            val=milp_oracle(root,now,b)
            assert val==(f[b][0] if b in f else None),(i,b,val,f.get(b))
            tests+=1
    print('full-expansion independent optimal MILP objectives',tests)
    print('all checks passed')


if __name__=='__main__':
    run()
