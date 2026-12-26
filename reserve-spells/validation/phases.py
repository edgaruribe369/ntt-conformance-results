"""Cross-check every real phase by partitioning the phase circle at data residues."""
# SPDX-License-Identifier: MIT
from check_spans import read_trace,supports,FILES
from optimize_independent import minimum
from mixed import worst
import json,sys


def phases(v,H):
    # t is integer. floor((t-s)/300) is constant on each (s-1,s].
    cuts = sorted({0,300}|{t%300 for _,_,t in v})
    results = []
    for x,y in zip(cuts,cuts[1:]):
        current = [(l,r,(t-y)//300) for l,r,t in v]
        results.append([x,y,worst(H,current,range(len(v)))[0]])
    return results


def check(path,plan):
    rows = []
    for row in json.load(open(plan)):
        name,level = row["route"],row["level"]
        t,x = read_trace(path,name)
        H,utc = supports(t,x,level,True)
        v = [(l,r,s) for (l,r,_),s in zip(utc,[s for s,h in zip(t,x) if h>=level],strict=True)]
        D = row["any_phase"]
        assert len(v)==row["eligible"]
        assert minimum(H,utc,D)==len(row["utc_at_common"])
        assert minimum(H,[(l,r,i) for i,(l,r,_) in enumerate(v)],D)==len(row["isolated"])
        assert worst(H,utc,row["utc_at_common"])[0]<=D
        assert worst(H,[(l,r,i) for i,(l,r,_) in enumerate(v)],row["isolated"])[0]<=D
        res = dict(route=name,level=level)
        for k,e in (('all','any_phase'),('utc_at_common','utc_plan_worst'),
                    ('unknown','any_phase'),('isolated','isolated_plan_worst')):
            ids = list(range(len(v))) if k=='all' else row[k]
            assert ids==sorted(set(ids)) and 0<=ids[0]<=ids[-1]<len(v)
            spans = phases([v[i] for i in ids],H)
            assert max(g for x,y,g in spans)==row[e]
            res[k]=dict(failed_width=sum(y-x for x,y,g in spans if g>D),spans=spans)
        print(name,level,res["utc_at_common"]["failed_width"],
              res["isolated"]["failed_width"],file=sys.stderr)
        rows.append(res)
    print(json.dumps(rows,separators=(',',':')))


if __name__=="__main__":
    check(*sys.argv[1:])
