# SPDX-License-Identifier: MIT
"""Read a concrete recorded frontier and verify its selected ID list."""
import json
from pathlib import Path
from study import scenario,input_weights
from signals import optimize,evaluate,caps

def run():
    data=json.loads((Path(__file__).parent/'witness.json').read_text())
    root,now=scenario(input_weights()[data['source']],data['seed'],data['mode'])
    assert now==data['now']
    assert caps(root,now)==data['safe_caps']
    sel=tuple(tuple(x) for x in data['selection'])
    v,c,expanded,vec=evaluate(root,now,sel,data['standalone'])
    assert (v,c,expanded,vec.hex())==(data['weight'],data['payload_bytes'],
                                    data['expanded'],data['vector_hex'])
    assert c<=data['budget']
    expect=optimize(root,now,max(r[0] for r in data['frontier']))
    assert [[b,val[0],val[1]] for b,val in expect.items()]==data['frontier']
    assert expect[data['budget']][:2]==(v,c)
    print('witness verified; exact frontier, bytes, value and standalone coverage')
    print('payload bytes',c,'modeled weight',v,'selected groups',len(sel))

if __name__=='__main__':
    run()
