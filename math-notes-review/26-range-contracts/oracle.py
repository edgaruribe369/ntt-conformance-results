"""Independent frontier oracle. Direct prefix states and Pareto pruning."""
from collections import defaultdict
from bisect import bisect_left,bisect_right


def oracle(model,requests):
    n,k,m,p,h=model
    useful=sum((b-a)*p for a,b in requests)
    prices=[[0]+[(t*p+h)*sum(a<x+t and b>x for a,b in requests)
                     for t in range(1,min(n-x,m)+1)] for x in range(n)]
    pending={0:[(-(k+1)*h,0,0)]}
    for j in range(k):
        working=defaultdict(dict)
        for x,states in pending.items():
            for t in range(max(1,n-x-(k-j-1)*m),min(m,n-x-(k-j-1))+1):
                row=working[x+t]
                a=p*(t-1)
                pre=a-h*j
                inc=a+h*(j+1)
                price=prices[x][t]
                for prior,b,c in states:
                    pair=(max(prior,pre),max(a+h,b,inc+prior))
                    value=c+price
                    if pair not in row or row[pair]>value:
                        row[pair]=value
        pending={}
        for x,row in working.items():
            peak_limit=[]
            price_limit=[]
            kept=[]
            for (prior,b),value in sorted(row.items()):
                i=bisect_right(peak_limit,b)
                if i and price_limit[i-1]<=value:
                    continue
                i=bisect_left(peak_limit,b)
                stop=i
                while stop<len(price_limit) and price_limit[stop]>=value:
                    stop+=1
                peak_limit[i:stop]=[b]
                price_limit[i:stop]=[value]
                kept.append((prior,b,value))
            pending[x]=kept
    best=[]
    for b,d in sorted((b,c-useful) for prior,b,c in pending[n]):
        if not best or d<best[-1][1]:
            best.append((b,d))
    return best


if __name__=='__main__':
    import csv
    from study import TRAIN, MODEL, ROOT
    for label,requests in TRAIN.items():
        f=oracle(MODEL,requests)
        with (ROOT/'frontiers.csv').open() as stream:
            assert f==[(int(r['worst_excess']),int(r['total_excess']))
                       for r in csv.DictReader(stream) if r['sample']==label]
        print(label,len(f))
