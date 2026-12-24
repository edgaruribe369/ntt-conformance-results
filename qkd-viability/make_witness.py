# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Write a reusable full-table witness, with acceptance and rejection examples."""
from dataclasses import asdict
import json
from envelope import Step,observe,compile,prepare,query

def main():
    paths=[[Step(2,(0,0)),Step(3,r),Step(2,q)] for r,q in [((2,0),(0,1)),((0,2),(1,0))]]
    msgs=observe(paths,1);kinds='AB';cap=[5,5];floor=[1,1]
    p=compile(paths,msgs,kinds);stored=prepare(p,cap,floor)
    assert stored.failure is None
    examples=[dict(initial=s,result=asdict(query(stored,s,True))) for s in ([3,3],[4,3])]
    data=dict(schema=1,paths=[[asdict(st) for st in path] for path in paths],messages=msgs,kinds=kinds,
              cap=cap,floor=floor,envelopes=[asdict(t) for t in stored.tables],examples=examples)
    print(json.dumps(data,indent=2,sort_keys=True))

if __name__=='__main__':main()
