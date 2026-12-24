"""Frozen three-worker design and the online collector. No I/O here."""
from struct import Struct
from random import Random
from itertools import product
from flow import decide

CAP=((3,3,0),(3,3,1),(0,0,8))
L=(6,6,9)
R=(2,4,7)
W=range(3)
CASES={
    'all':CAP,
    'edge':((1,2,0),(1,2,1),(0,0,6)),
    'shift':((1,2,0),(0,3,1),(0,0,6)),
    'cut':((1,1,0),(1,2,0),(0,0,8)),
    'spare':((2,3,0),(2,2,1),(0,0,7)),
    'old':((3,3,0),(3,3,0),(0,0,6)),
    'thin':((0,1,0),(0,1,1),(0,0,7)),
    'slack':((1,3,0),(1,3,0),(0,0,8)),
}
SCENES=('ordered','reordered','no_exact','split','silent')
REPS=6
SEEDS=(23711,98731)
FRAME=Struct('>HBcBBB')
HEAD='seed cohort scene case rep step worker kind a b c due_us elapsed_ns compute_ns full flow residue either fused deficit'.split()
ROLES=('full','flow','residue','either','fused')
P='pending'


def workload(seed):
    trials=list(product(SCENES,CASES,range(REPS)))
    Random(seed).shuffle(trials)
    return trials


def schedule(seed,n,w,scene):
    """Offsets are relative to each worker's completion of validation."""
    rng=Random(1000000*seed+n*10+w)
    order='CEFB' if scene=='reordered' else 'BECF'
    plan=[]
    for k,kind in enumerate(order):
        delay=(0,2000,5000,10000)[k]+rng.randrange(1200)
        if scene=='silent' and w==2:
            continue
        if scene=='no_exact' and (kind=='E' or (w==1 and kind=='F')):
            continue
        if scene=='split' and ((w==0 and kind=='C') or (w==1 and kind=='F')):
            continue
        plan.append((delay,kind))
    if plan and w==0:
        plan.append((plan[0][0]+500,plan[0][1]))
    return sorted(plan)


def vector_sum(rows):
    return tuple(map(sum,zip(*rows)))


def verdict(x):
    return 'pass' if all(a>=b for a,b in zip(x,R)) else 'fail'


def digits(x,binary):
    m,n=(8,4) if binary else (5,3)
    return ((sum(x)%4)*m+x[0]%m)*n+x[1]%n


def payload(kind,x):
    if kind=='F':
        return x
    if kind=='B':
        return sum(x)//2,0,0
    if kind=='E':
        return sum(x),0,0
    if kind=='C':
        return digits(x,False),digits(x,True),0
    raise ValueError('unknown packet')


def folded(bands,codes,binary):
    m,n=(8,4) if binary else (5,3)
    t=u=v=0
    for code in codes:
        a,b=divmod(code,n)
        c,d=divmod(a,m)
        if not 0<=c<4:
            raise ValueError('code outside range')
        t,u,v=(t+c)%4,(u+d)%m,(v+b)%n
    lo=sum(a for a,b in bands)
    hi=sum(b for a,b in bands)
    T=lo+(t-lo)%4
    if hi-lo>3 or T>hi:
        raise ValueError('missing or contradictory band')
    x=L[0]-(L[0]-u)%m
    y=L[1]-(L[1]-v)%n
    z=T-x-y
    return 'pass' if x>=R[0] and y>=R[1] and R[2]<=z<=L[2] else 'fail'


def accept(store,w,kind,data):
    if w not in W or kind not in ('F','E','B','C'):
        raise ValueError('packet identity')
    key=(w,kind)
    if key in store and store[key]!=data:
        raise ValueError('conflicting packet')
    if kind=='F' and not all(0<=a<=b for a,b in zip(data,CAP[w])):
        raise ValueError('report exceeds manifest')
    store[key]=data


def policies(store):
    full=P
    if all((w,'F') in store for w in W):
        full=verdict(vector_sum(store[w,'F'] for w in W))
    bounds=[]
    missing=[]
    known=[0,0,0]
    for w in W:
        lo,hi=0,sum(CAP[w])
        if (w,'B') in store:
            lo=2*store[w,'B'][0]
            hi=min(lo+1,hi)
        if (w,'E') in store:
            t=store[w,'E'][0]
            lo,hi=max(lo,t),min(hi,t)
        if (w,'F') in store:
            x=store[w,'F']
            if not lo<=sum(x)<=hi:
                raise ValueError('detail conflicts with summary')
            known=vector_sum((known,x))
            lo=hi=0
            missing.append((0,0,0))
        else:
            missing.append(CAP[w])
        bounds.append((lo,hi))
    result=decide(known,R,missing,bounds)
    flow=result['status']
    if flow=='inconsistent':
        raise ValueError('inconsistent margins')
    residue=P
    if all((w,k) in store for w in W for k in 'BC'):
        starts=[2*store[w,'B'][0] for w in W]
        bands=[(a,min(a+1,sum(CAP[w]))) for w,a in enumerate(starts)]
        residue=folded(bands,[store[w,'C'][0] for w in W],False)
        native=folded(bands,[store[w,'C'][1] for w in W],True)
        assert residue==native
    yes={k for k in (flow,residue) if k!=P}
    if len(yes)>1:
        raise ValueError('disagreement')
    either=next(iter(yes),P)
    # Use any full row in place of a missing code and band.
    fused=either
    if fused==P and all((w,'F') in store or
                         ((w,'C') in store and ((w,'B') in store or (w,'E') in store)) for w in W):
        bands=[]
        codes=[]
        for w in W:
            if (w,'F') in store:
                x=store[w,'F']
                bands.append((sum(x),sum(x)))
                codes.append(digits(x,False))
            else:
                bands.append(bounds[w])
                codes.append(store[w,'C'][0])
        fused=folded(bands,codes,False)
    return full,flow,residue,either,fused,result['deficit']
