# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import argparse
import json
from clock import extremes,realize
from metro import read,branches


def analyze(data):
    a,b=branches(data)
    times=sorted(a.keys() & b.keys())
    epochs=[(t-times[0])//3600 for t in times]
    y=[b[t]-a[t] for t in times]
    rows=[]
    radius=40
    for w in (20,40,60,120):
        for j in (0,4):
            groups=[[] for _ in range(1+max(epochs))]
            for m,x in zip(epochs,y):
                groups[m].append((x,w,j,1))
            out=[]
            for step in (0,2,10,80):
                low,high=extremes(groups,radius,step)
                for i,(score,path) in enumerate((low,high)):
                    if (any(abs(v)>radius for v in path) or
                        any(abs(v-u)>step for u,v in zip(path,path[1:])) or
                        realize(groups,path,bool(i))!=score):
                        raise ArithmeticError('invalid clock witness')
                out.append([step,low[0],high[0]])
            rows.append(dict(width=w,jitter=j,zero_nominal=sum(abs(x)<=w for x in y),
                             separate=[sum(abs(x)+radius+j<=w for x in y),
                                       sum(abs(x)<=w+j+radius for x in y)],
                             joint=out))
    return dict(input_rows=[len(a),len(b)],matched=len(y),span_seconds=times[-1]-times[0],
                tick='0.5 ps',range_ticks=[min(y),max(y)],epochs=max(epochs)+1,
                radius_ticks=radius,joint_columns=['max_step_ticks','minimum','maximum'],
                rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    print(json.dumps(analyze(read(args.archive,args.download)),indent=2))
