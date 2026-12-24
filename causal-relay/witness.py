# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Produce and verify a small standalone observed-prefix certificate."""
import json,sys
from dataclasses import asdict
from causal import Step,observe,build,minimum,simulate,verify_negative


def fixture():
    d=100
    paths=[[Step(d,(0,0)),Step(2*d,r)] for r in [(d,0),(0,d)]]
    msg=observe(paths)
    graph=build(paths,msg,[0,0],'AB')
    return paths,graph


def record():
    paths,g=fixture()
    K,policy,proof,*_=minimum(g)
    assert K==125
    return dict(capacity=K,policy=policy,predecessor_proof=proof,
                original_edges=[asdict(e) for e in g.edges],
                names=g.names,history_decisions=g.info_paths)


def verify(r):
    paths,g=fixture()
    assert [asdict(e) for e in g.edges]==r['original_edges']
    assert g.names==r['names'] and g.info_paths==r['history_decisions']
    K=r['capacity']
    assert simulate(paths,g,[0,0],'AB',K,r['policy'])
    b,a=verify_negative(g,K-1,r['predecessor_proof'])
    print('Witness verifies:',K,'units feasible, predecessor total',b+a*(K-1),
          'intercept',b,'coefficient',a,'DAG terms',len(r['predecessor_proof']))


if __name__=='__main__':
    if len(sys.argv)==2:
        with open(sys.argv[1]) as stream:verify(json.load(stream))
    else:print(json.dumps(record(),indent=2))
