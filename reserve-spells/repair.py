"""Append records while source data still exist, keeping prior UTC selections."""
# SPDX-License-Identifier: MIT
import sys,json
from replay import load,pick
from drifting import solve,worst


def repair(directory,p):
    H,v=load(directory,p['route'],p['level'],1)
    prior=p['utc_at_common']
    chosen=solve(v,H,p["any_phase"],300,1,required=prior)
    assert set(prior)<=set(chosen)
    assert worst(pick(v,chosen),H,300,1)==p["any_phase"]
    delta=sorted(set(chosen)-set(prior))
    print(p["route"],p["level"],len(delta),file=sys.stderr)
    return delta


if __name__=="__main__":
    print(json.dumps([repair(sys.argv[1],p) for p in json.load(open('plans.json'))]))
