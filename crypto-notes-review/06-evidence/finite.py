"""Two finite list experiments. Vertices are 0,...,n-1. No external inputs."""
from itertools import product,combinations
from collections import Counter
import argparse, json
from pathlib import Path


def study(n,policy):
    edges=list(combinations(range(n),2))
    hist=[0]*(1<<len(edges))
    choices=[]
    for i in range(1,len(edges)+1):
        triple=(1,2,3) if policy=='uniform' else (-i,0,i)
        choices.append((None,)+triple)
    for word in product(*choices):
        mask=0
        sums=[0]*n
        for j,w in enumerate(word):
            if w is not None:
                a,b=edges[j]
                mask |= 1<<j
                sums[a]+=w
                sums[b]+=w
        if all(w is None or sums[a]!=sums[b] for w,(a,b) in zip(word,edges)):
            hist[mask]+=1
    eligible=0
    table=Counter()
    for mask,total in enumerate(hist):
        present=[e for j,e in enumerate(edges) if mask>>j&1]
        deg=Counter(v for e in present for v in e)
        isolated=any(deg[a]==1 and deg[b]==1 for a,b in present)
        if (total==0)!=isolated:
            raise AssertionError((n,policy,mask,total))
        eligible+=int(not isolated)
        table[len(present)]+=total
    return dict(n=n,policy=policy,graphs=len(hist),eligible=eligible,
                attempts=4**len(edges),valid=sum(hist),valid_by_edge_count=dict(sorted(table.items())),
                min_positive_completions=min(v for v in hist if v))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    rows=[study(n,p) for n in (4,5) for p in ('uniform','varying')]
    output=json.dumps(rows,indent=2)+'\n'
    if args.check:
        if output!=Path(__file__).with_name('finite.json').read_text():
            raise SystemExit('Unexpected result')
        print('Verified four finite experiments')
    else:
        print(output,end='')
