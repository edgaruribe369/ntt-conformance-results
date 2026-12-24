"""Self-contained quota benchmark using only the standard library and Paper 17."""
import argparse
import csv
import gc
from itertools import product
from pathlib import Path
import platform
import random
from statistics import median
import struct
import sys
from time import perf_counter_ns, process_time_ns

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from quota import Quotas

SEED=2026122301
RUNS=21
CASES=96
CONFIGS=((8,100,95),(16,1000,995))
COLUMNS='system machine python seed d limit quota repeat order method messages passes payload_bytes total_bits cpu_ns elapsed_ns'.split()


def width(states):
    return ((states-1).bit_length()+7)//8


def pack_digits(initial, digits, base):
    x=initial
    for v in digits:
        x=x*base+v
    return x


def unpack_digits(x, count, base):
    out=[0]*count
    for i in reversed(range(count)):
        x,out[i]=divmod(x,base)
    return x,tuple(out)


class Words:
    """Plain fixed-width uint16 group, update sums mod 65536."""
    name='words16'
    def __init__(self,d,L,r):
        self.d,self.r=d,r
        self.codec=struct.Struct('>'+str(d)+'H')
        self.nbytes=self.codec.size
        self.zero=(0,)*d

    def wire(self,x):
        return self.codec.pack(*(a&65535 for a in x))

    def update(self,state,data):
        return tuple((x+y)&65535 for x,y in zip(state,self.codec.unpack(data)))

    def verdict(self,state,total):
        return min(state)>=self.r


class Packed:
    """Mixed-radix transport. Expand to d residues in the accumulator."""
    name='packed'
    def __init__(self,d,L,r):
        self.d,self.r,self.base=d,r,L+1
        self.nbytes=width(self.base**d)
        self.zero=(0,)*d

    def wire(self,x):
        a=pack_digits(0,(v%self.base for v in x),self.base)
        return a.to_bytes(self.nbytes,'big')

    def update(self,state,data):
        _,z=unpack_digits(int.from_bytes(data,'big'),self.d,self.base)
        return tuple((x+y)%self.base for x,y in zip(state,z))

    def verdict(self,state,total):
        return min(state)>=self.r


class Original:
    """Published general quotient with the original ranked-label accumulator."""
    name='ranked'
    def __init__(self,d,L,r):
        self.q=Quotas((L,)*d,(r,)*d)
        self.nbytes=width(self.q.states)
        self.zero=self.q.encode((0,)*d)

    def wire(self,x):
        return self.q.encode(x).to_bytes(self.nbytes,'big')

    def update(self,state,data):
        return self.q.merge(state,int.from_bytes(data,'big'))

    def verdict(self,state,total):
        return self.q.outcome(state)


class Carry:
    """Specialized uniform limits and quotas. The decoder uses a short pass interval."""
    name='carry'
    def __init__(self,d,L,r):
        self.d,self.r,self.s=d,r,L-r+1
        self.R=d*r
        self.M=self.R+self.s
        self.maximum=d*L
        if not (d>=1 and 1<=r<=L and self.maximum-self.R<self.M):
            raise ValueError('requires d*(s-1) < M and 1 <= r <= L')
        self.mod=self.s**(d-1)
        self.nbytes=width(self.M*self.mod)
        self.zero=(0,(0,)*(d-1))

    def wire(self,x):
        q,t=divmod(sum(x),self.M)
        a=pack_digits(t,((v-self.r*q)%self.s for v in x[:-1]),self.s)
        return a.to_bytes(self.nbytes,'big')

    def update(self,state,data):
        t,y=state
        u,z=unpack_digits(int.from_bytes(data,'big'),self.d-1,self.s)
        k,v=divmod(t+u,self.M)
        return v,tuple((a+b-self.r*k)%self.s for a,b in zip(y,z))

    def verdict(self,state,total):
        t,a=state
        q=int(t<self.R)
        T=t+self.M*q
        if T>self.maximum:
            return False
        excess=T-self.R-sum((v+self.r*(q-1))%self.s for v in a)
        return 0<=excess<self.s


class Side:
    """Supplement only. A separate trusted source provides the exact final total."""
    name='side'
    def __init__(self,d,L,r):
        self.d,self.r,self.s=d,r,L-r+1
        self.nbytes=width(self.s**(d-1))
        self.zero=(0,)*(d-1)

    def wire(self,x):
        a=pack_digits(0,(v%self.s for v in x[:-1]),self.s)
        return a.to_bytes(self.nbytes,'big')

    def update(self,state,data):
        _,z=unpack_digits(int.from_bytes(data,'big'),self.d-1,self.s)
        return tuple((x+y)%self.s for x,y in zip(state,z))

    def verdict(self,state,total):
        excess=total-self.d*self.r-sum((v-self.r)%self.s for v in state)
        return 0<=excess<self.s


METHODS=(Words,Packed,Original,Carry,Side)


def histories(d,L,r):
    """Independent fixture: eight signed batches plus one retraction and replacement."""
    rng=random.Random(SEED+d)
    for i in range(CASES):
        end=[rng.randint(r,L) for _ in range(d)]
        j=rng.randrange(d)
        end[j]=r-(i%2)
        # Partition the final successes uniformly over eight collectors.
        batches=[[0]*d for _ in range(8)]
        for col,n in enumerate(end):
            for _ in range(n):
                batches[rng.randrange(8)][col]+=1
        which=rng.randrange(8)
        replacement=batches[which][:]
        # Before correction, this class alone reverses the eventual verdict.
        if i%2==0:
            which=next(k for k in range(8) if batches[k][j])
            replacement=batches[which][:]
        batches[which][j]+=1 if i%2 else -1
        assert (min(map(sum,zip(*batches)))>=r) == bool(i%2)
        stream=batches+[[-v for v in batches[which]],replacement]
        assert list(map(sum,zip(*stream)))==end
        assert all(0<=v<=L for v in end)
        yield tuple(tuple(v) for v in stream),sum(end),min(end)>=r


def play(method,stream,total):
    state=method.zero
    for x in stream:
        data=method.wire(x)
        state=method.update(state,data)
    return method.verdict(state,total)


def execute(method,streams):
    return [play(method,stream,total) for stream,total,_ in streams]


def verify():
    points=0
    for d in range(1,5):
        for L in range(1,6):
            for r in range(1,L+1):
                if d*(L-r)>=d*r+L-r+1:
                    continue
                methods=[factory(d,L,r) for factory in METHODS]
                for x in product(range(L+1),repeat=d):
                    # Include large signed intermediate states and the near-zero alias.
                    a=tuple((j+1)*(-13)**(j+3) for j in range(d))
                    y=tuple(v-w for v,w in zip(x,a))
                    for m in methods:
                        assert play(m,(x,),sum(x))==(min(x)>=r)
                        assert play(m,(a,y),sum(x))==(min(x)>=r)
                    points+=1
    print('Small valid vectors, each direct and with signed prefixes:',points)
    for config in CONFIGS:
        streams=list(histories(*config))
        answer=[ok for _,_,ok in streams]
        assert sum(answer)==CASES//2
        for factory in METHODS:
            method=factory(*config)
            assert execute(method,streams)==answer
            for stream,total,ok in streams:
                before=sum(map(sum,stream[:8]))
                assert play(method,stream[:8],before)!=ok
                assert all(len(method.wire(x))==method.nbytes for x in stream)
    print('Every final and pre-correction verdict matched the count oracle.')


def collect(path):
    with path.open('x',newline='') as target:
        writer=csv.writer(target,lineterminator='\n')
        writer.writerow(COLUMNS)
        metadata=(platform.system()+platform.release(),platform.machine(),platform.python_version(),SEED)
        rng=random.Random(SEED)
        for d,L,r in CONFIGS:
            methods=[factory(d,L,r) for factory in METHODS]
            streams=list(histories(d,L,r))
            expected=[v for _,_,v in streams]
            for k in range(-3,RUNS):
                rng.shuffle(methods)
                for order,m in enumerate(methods):
                    gc.disable()
                    try:
                        t=perf_counter_ns()
                        c=process_time_ns()
                        result=execute(m,streams)
                        cpu=process_time_ns()-c
                        elapsed=perf_counter_ns()-t
                    finally:
                        gc.enable()
                    assert result==expected
                    if k>=0:
                        bits=(d*L).bit_length() if m.name=='side' else 0
                        writer.writerow([*metadata,d,L,r,k,order,m.name,10*CASES,sum(result),
                                         m.nbytes,bits,cpu,elapsed])


def summarize(path):
    with path.open(newline='') as source:
        reader=csv.DictReader(source)
        assert reader.fieldnames==COLUMNS
        rows=list(reader)
    assert len(rows)==len(CONFIGS)*RUNS*len(METHODS)
    for config in CONFIGS:
        d,L,r=config
        block=[row for row in rows if tuple(int(row[k]) for k in ('d','limit','quota'))==config]
        for k in range(RUNS):
            assert sorted(int(row['order']) for row in block if int(row['repeat'])==k)==list(range(len(METHODS)))
        for factory in METHODS:
            method=factory(*config)
            data=[a for a in block if a['method']==method.name]
            assert sorted(int(a['repeat']) for a in data)==list(range(RUNS))
            for a in data:
                assert int(a['messages'])==10*CASES and int(a['passes'])==CASES//2
                assert int(a['payload_bytes'])==method.nbytes and int(a['seed'])==SEED
                assert int(a['total_bits'])==((d*L).bit_length() if method.name=='side' else 0)
                assert int(a['cpu_ns'])>0 and int(a['elapsed_ns'])>0
            cpu=[int(a['cpu_ns'])/(1000*CASES) for a in data]
            wall=[int(a['elapsed_ns'])/(1000*CASES) for a in data]
            print(config,method.name,method.nbytes,'B/message, CPU us/replay min median max',
                  *(round(v,3) for v in (min(cpu),median(cpu),max(cpu))),
                  'wall median',round(median(wall),3))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--run',type=Path,metavar='NEW.csv')
    args=p.parse_args()
    verify()
    if args.run:
        collect(args.run)
    summarize(args.run or HERE/'timing.csv')
