"""Offline admission and first action for one deterministic scheduling state."""
import argparse
import json
from checkpoint import fixed, layers, require, uncapped


def plan(n,c,h,b,r,slack):
    require(n,c,h,b,r)
    if type(slack) is not int or slack<0:
        raise ValueError("slack must be a nonnegative integer")
    delay=h*r if n else 0
    first=None
    for a,V,D in layers(n,c,h,b,decisions=True):
        reserve=V[h][n]+delay
        if reserve<=slack and first is None:
            first=a
    k=D[h][n]
    result=dict(required=reserve,margin=slack-reserve,first_feasible_cap=first,
                fixed_required=fixed(n,c,h,b,r)[0],
                uncapped_required=uncapped(n,c,h)+delay)
    if first is None:
        result["decision"]="decline"
    elif n==0:
        result["decision"]="complete"
    else:
        result.update(decision="save" if k<n else "finish",work_first=k)
        if k<n:
            result["after_success"]=dict(n=n-k,c=c,h=h,b=b-1,r=r,slack=slack-c)
        if h:
            result["after_latest_failure"]=dict(n=n,c=c,h=h-1,b=b-int(k<n),
                r=r,slack=slack-k-c*int(k<n)-r)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg,meaning in zip("n c h b r slack".split(),
                           ("work remaining","save duration","remaining faults",
                            "attempts available","protected recovery","time beyond work")):
        p.add_argument(arg,type=int,help=meaning)
    print(json.dumps(plan(**vars(p.parse_args())),indent=2))
