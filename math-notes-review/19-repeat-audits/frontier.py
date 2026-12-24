"""Exact minimax risk with a bounded chance of changing the failure set."""
import json
from pathlib import Path
from paired import game, Q, risk, grids, compact

ROOT=Path(__file__).resolve().parent
ARGS=(4,4,2,3,11,3)
ROWS,COLS=grids(*ARGS)
M=tuple(tuple(risk(4,s,x) for x in COLS) for s in ROWS)
S=[j for j,x in enumerate(COLS) if sum(h for _,_,h in x)==3]
PAIRS=[(i,j) for i in S for j in range(len(COLS))]


def payoff(p):
    return [sum(w*M[i][j] for i,w in p.items()) for j in range(len(COLS))]


def endpoints(p):
    y=payoff(p)
    return max(y[i] for i in S),max(y)


def evaluate(line,x):
    return (1-x)*line[0]+x*line[1]


def matrix(x):
    return [[(1-x)*row[i]+x*row[j] for i,j in PAIRS] for row in M]


def trace():
    queries={}
    def optimum(x):
        if x not in queries:
            v,p,d=game(matrix(x))
            line=endpoints(p)
            assert evaluate(line,x)==v
            queries[x]=(v,line,p,d)
        return queries[x]
    def build(lo,hi):
        left=optimum(lo)[1]
        right=optimum(hi)[1]
        if left==right:
            return
        a,b=left
        c,d=right
        x=(c-a)/(b-a-d+c)
        assert lo<=x<=hi
        y=optimum(x)
        if y[0]<evaluate(left,x):
            assert lo<x<hi
            build(lo,x)
            build(x,hi)
    build(Q(0),Q(1))
    # Record every checked parameter, including any extra interior points.
    points=sorted(queries)
    pieces=[]
    for lo,hi in zip(points,points[1:]):
        for _,line,p,_ in queries.values():
            if all(evaluate(line,t)==queries[t][0] for t in (lo,hi)):
                break
        else:
            raise AssertionError('unverified interval')
        pieces.append((lo,hi,*line,p))
    return queries,pieces


def serial(d):
    return {str(i):str(w) for i,w in d.items()}


def export():
    q,pieces=trace()
    return dict(parameters=ARGS,
                row_ids=[compact(x) for x in ROWS],column_ids=[compact(x) for x in COLS],
                lower=[dict(beta=str(t),value=str(q[t][0]),
                            pairs=[[i,j,str(w)] for (i,j),w in
                                   ((PAIRS[k],v) for k,v in q[t][3].items())]) for t in sorted(q)],
                upper=[dict(left=str(l),right=str(h),stable=str(a),unrestricted=str(b),
                            weights=serial(p)) for l,h,a,b,p in pieces])


def confirm(record):
    """Verify every endpoint and every interval using only weighted sums."""
    assert tuple(record['parameters'])==ARGS
    assert record['row_ids']==list(map(compact,ROWS))
    assert record['column_ids']==list(map(compact,COLS))
    values={}
    for col in record['lower']:
        t=Q(col['beta'])
        d={(i,j):Q(w) for i,j,w in col['pairs']}
        assert set(d)<=set(PAIRS) and sum(d.values())==1 and min(d.values())>0
        bottom=min(sum(w*((1-t)*m[i]+t*m[j]) for (i,j),w in d.items()) for m in M)
        assert bottom==Q(col['value'])
        values[t]=bottom
    start=Q(0)
    for r in record['upper']:
        a,b=Q(r['left']),Q(r['right'])
        assert start==a<b<=1
        p={int(i):Q(w) for i,w in r['weights'].items()}
        assert min(p)>=0 and max(p)<len(ROWS) and min(p.values())>0 and sum(p.values())==1
        line=Q(r['stable']),Q(r['unrestricted'])
        assert line==endpoints(p)
        assert all(evaluate(line,t)==values[t] for t in (a,b))
        print(a,b,*line,'supports',len(p))
        if values[a]<=Q(1,20)<values[b]:
            print('5% threshold', (Q(1,20)-line[0])/(line[1]-line[0]))
        start=b
    assert start==1


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=ROOT/'frontier.json'
    if sys.argv[1:]==['--build']:
        data=export()
        confirm(data)
        p.write_text(json.dumps(data,indent=2)+'\n')
    else:
        confirm(json.loads(p.read_text()))
