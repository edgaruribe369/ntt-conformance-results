# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from route import evaluate,law,subsets,np,require
import json
def main():
    result={'costs':{},'runs':{},'totals':{}}
    for h in range(1,15):
        masks,weights,value=law(h)
        best=float(subsets(h)[1].max(axis=1).min())
        result['costs'][h]=dict(arbitrary=value,prefix=law(h,True)[2],deterministic=best,
                                mixture=[["".join(map(str,row.astype(int))),float(w)] for row,w in zip(masks,weights)])
    for seed in (17,41,79):
        with np.load('run-%d.npz'%seed) as d:
            data={k:d[k] for k in d}
        record={'epoch':int(data['epoch']),'scenarios':{}}
        for name,c,temp in [('intent',0.,1.),('hierarchy',.4,1.),('diffuse',0.,2.),('diffuse_hierarchy',.4,2.)]:
            record['scenarios'][name]=evaluate(data,c,temp)
        result['runs'][seed]=record
    result['totals']['online_checks']=sum(j['online_checks'] for r in result['runs'].values() for j in r['scenarios'].values())
    return result

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
