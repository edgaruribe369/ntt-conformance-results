"""Replay every timed decision, independently check the two 791-hit cohorts."""
from protocol import (BATCH, BLOCKS, D, L, R, ROOT, COLS, ROUNDS, CASES,
                      read, replay, report, changes, counts)


def test(root):
    rows=read('restores.csv',COLS,root)
    equal=[]
    n=0
    for t in range(ROUNDS):
        for case in CASES:
            data=[x for x in rows if x['trial']==t and x['case']==case]
            slots=[x for x in data if x['current']]
            times=sorted(x['end_ns'] for x in slots)
            by_class=[sorted(x['end_ns'] for x in slots if x['slot']//L==j) for j in range(D)]
            deadline=max((g[R-1] if len(g)>=R else float('inf')) for g in by_class)
            limits=[200000,5000000]
            if root.name=='repeat' and case=='clear' and t in (1,2):
                equal.append((times[790],times[791],deadline))
                limits.extend([197708,200583])
            for tau in limits:
                hits=counts(x['slot'] for x in slots if x['end_ns']<=tau)
                packets=[]
                for k in range(BLOCKS):
                    block=data[k*BATCH:(k+1)*BATCH]
                    yes=[x['slot'] for x in block if x['current'] and x['end_ns']<=tau]
                    for h,change in enumerate(changes([x['slot'] for x in block],yes)):
                        packets.append(report(t,case,k,h,change))
                states,ok=replay(packets,sum(hits),t,case)
                assert ok==[min(hits)>=R]*5==[tau>=deadline]*5
                assert tuple(states[0])==hits
                n+=len(ok)
                if root.name=='repeat' and case=='clear' and t in (1,2) and tau!=5000000:
                    assert hits==((100,100,100,95,100,100,100,96) if t==1 else
                                  (100,100,100,97,100,100,100,94))
                    print('Clear',t,tau,hits,sum(hits),ok)
    print(root.name,'offline timed decisions',n)
    if root.name=='repeat':
        assert equal==[(197708,200584,196625),(196667,201917,203917)]
        (a,b,c),(d,e,f)=equal
        assert c<=max(a,d)<min(b,e)<=f
        print('Equal-total opposite decisions in ns',max(a,d),'through',min(b,e)-1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    for name in ('trace','repeat'):
        test(ROOT/name)
