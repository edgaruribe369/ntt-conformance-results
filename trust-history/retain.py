# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One-pass choice of archive indices for complete, ordered joint inventories."""
import argparse
import json
from pathlib import Path

def select(inventories):
    """Yield (source index, state) for first, forced interior and last inputs."""
    previous=None
    touched=set()
    names=None
    for i,item in enumerate(inventories):
        if not isinstance(item,dict) or not item:
            raise ValueError('expected a nonempty object of source to list')
        if names is None:
            names=set(item)
        if set(item)!=names:
            raise ValueError('missing or unexpected source')
        current={}
        for name,keys in item.items():
            if (not isinstance(keys,list) or any(not isinstance(k,str) or not k for k in keys)
                    or len(keys)!=len(set(keys))):
                raise ValueError('identities must be unique nonempty strings per source')
            current[name]=frozenset(keys)
        if previous is None:
            yield i,current
        else:
            changed=set()
            for name in names:
                changed.update(previous[name]^current[name])
            if touched & changed:
                yield i-1,previous
                touched.clear()
            touched.update(changed)
        previous=current
    if previous is None:
        raise ValueError('no inventories')
    if i:
        yield i,previous

def episodes(records, days):
    """Yield joint snapshots witnessing each eligible closed disagreement at least once."""
    from itertools import combinations
    from datetime import datetime, timedelta
    if days<0:
        raise ValueError('negative minimum duration')
    previous=None
    active={}
    last=0
    for i,row in enumerate(records):
        if not isinstance(row,dict) or set(row)!={'at','stores'}:
            raise ValueError('expected at and stores')
        now=datetime.strptime(row['at'],'%Y-%m-%dT%H:%M:%SZ')
        cur=row['stores']
        if not isinstance(cur,dict) or len(cur)<2:
            raise ValueError('at least two stores required')
        for members in cur.values():
            if (not isinstance(members,list) or any(not isinstance(v,str) or not v for v in members)
                    or len(set(members))!=len(members)):
                raise ValueError('invalid identity list')
        if previous is not None and (now<=then or set(cur)!=set(previous['stores'])):
            raise ValueError('unexpected time or source')
        gaps={(a,b,k) for a,b in combinations(sorted(cur),2) for k in set(cur[a])^set(cur[b])}
        if i==0:
            yield 0,row
        else:
            needed=False
            for g in set(active)-gaps:
                first,when=active.pop(g)
                if first>last and now-when>=timedelta(days=days):
                    needed=True
            if needed:
                last=i-1
                yield last,previous
        for g in gaps-set(active):
            active[g]=(i,now)
        previous=row
        then=now
    if previous is None:
        raise ValueError('no inventories')
    if i:
        yield i,previous

def unique(pairs):
    obj=dict(pairs)
    if len(pairs)!=len(obj):
        raise ValueError('duplicate source')
    return obj

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('jsonl',type=Path)
    parser.add_argument('--days',type=int,help='retain witnesses for completed disagreements lasting at least this many days')
    args=parser.parse_args()
    with args.jsonl.open(encoding='utf8') as file:
        records=(json.loads(line,object_pairs_hook=unique) for line in file)
        if args.days is not None:
            for i,row in episodes(records,args.days):
                print(json.dumps({'index':i,'snapshot':row},sort_keys=True))
            return
        for i,state in select(records):
            print(json.dumps({'index':i,'snapshot':{k:sorted(v) for k,v in state.items()}},
                             sort_keys=True))

if __name__=='__main__':
    main()
