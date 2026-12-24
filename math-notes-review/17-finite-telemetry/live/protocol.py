"""Frozen local validation study. Python 3.11+, no external dependencies."""
import csv
import io
from pathlib import Path
from random import Random
from struct import Struct
from bench.compare import METHODS

ROOT=Path(__file__).resolve().parent
D,L,R=8,100,95
ROUNDS=3
BATCH=40
SLOTS=D*L
BLOCKS=SLOTS//BATCH
DEADLINE=5_000_000
CASES={
    'clear':(100,)*8,
    'edge':(95,)*8,
    'shift':(94,96)+(95,)*6,
    'short':(95,)*7+(94,),
    'masked':(94,)+(100,)*7,
}
COLS='trial case seq slot size archive_ns validation_ns end_ns current'.split()
ACKCOLS='trial case block phase replay_ns label_ns'.split()
CODECS=[cls(D,L,R) for cls in METHODS]
HEADER=Struct('>HBBHH')  # schema, trial, case, block, phase
SCHEMA=1


def schedule(trial,case):
    """Reproducible, complete workload. Forty slots, five of each class per batch."""
    rng=Random(7700+trial*101+list(CASES).index(case))
    groups=[]
    for j in range(D):
        g=list(range(L*j,L*(j+1)))
        rng.shuffle(g)
        groups.append(g)
    result=[]
    for k in range(BLOCKS):
        b=[v for group in groups for v in group[k*5:(k+1)*5]]
        rng.shuffle(b)
        result+=b
    assert sorted(result)==list(range(SLOTS))
    return result


def size(slot):
    return 1024*(1,4,16,64)[slot//L%4]


def counts(slots):
    x=[0]*D
    for slot in slots:
        x[slot//L]+=1
    return tuple(x)


def report(trial,case,block,phase,x):
    return HEADER.pack(SCHEMA,trial,list(CASES).index(case),block,phase)+b''.join(c.wire(x) for c in CODECS)


def changes(slots,validated):
    x=counts(slots)
    return (x,tuple(-z for z in x),counts(validated))


def decode(packet):
    if len(packet)!=HEADER.size+sum(c.nbytes for c in CODECS):
        raise ValueError('incorrect record length')
    v,trial,case,block,phase=HEADER.unpack_from(packet)
    if v!=SCHEMA or trial>=ROUNDS or case>=len(CASES) or block>=BLOCKS or phase>=3:
        raise ValueError('record outside manifest')
    return trial,case,block,phase


def replay(packets,total,trial,case):
    """State rebuilt from ordered, de-duplicated journal. Total is side information only."""
    if len(packets)!=3*BLOCKS or not 0<=total<=SLOTS:
        raise ValueError('incomplete manifest')
    states=[c.zero for c in CODECS]
    for i,p in enumerate(packets):
        a,b,k,h=decode(p)
        if (a,b,k,h)!=(trial,list(CASES).index(case),i//3,i%3):
            raise ValueError('unexpected cohort, step or revision')
        pos=HEADER.size
        for j,c in enumerate(CODECS):
            states[j]=c.update(states[j],p[pos:pos+c.nbytes])
            pos+=c.nbytes
    predicted=[c.verdict(state,total if c.name=='side' else None)
               for c,state in zip(CODECS,states)]
    return states,predicted


def read(name,cols,root=ROOT):
    with (root/name).open() as src:
        r=csv.DictReader(src)
        assert r.fieldnames==cols
        return [{k:(v if k=='case' else int(v)) for k,v in row.items()} for row in r]


def quantile(values,p):
    return sorted(values)[(len(values)*p+99)//100-1]


def analyze(root=ROOT/'trace'):
    flags='pending duplicate conflict words packed ranked carry side'.split()
    checks=read('checks.csv',['trial','case']+flags,root)
    assert len(checks)==ROUNDS*len(CASES)
    events=read('restores.csv',COLS,root)
    acks=read('journal.csv',ACKCOLS,root)
    assert len(events)==ROUNDS*len(CASES)*SLOTS and len(acks)==ROUNDS*len(CASES)*BLOCKS*3
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow('trial case validated minimum quota_ok global_ok provisional_ok hits_5ms timed_quota_ok p50_ns p95_ns p99_ns max_ns'.split())
    for t in range(ROUNDS):
        for case,reference in CASES.items():
            rows=[x for x in events if (x['trial'],x['case'])==(t,case)]
            packets=[]
            observed=schedule(t,case)
            assert len(rows)==SLOTS and [x['slot'] for x in rows]==observed
            for i,e in enumerate(rows):
                j,u=divmod(e['slot'],L)
                assert e['seq']==i and e['size']==size(e['slot'])
                assert e['current']==int(u<reference[j])
                assert e['archive_ns']>0 and e['validation_ns']>0
                assert e['end_ns']>=e['archive_ns']+e['validation_ns']
            for block in range(BLOCKS):
                group=rows[block*BATCH:(block+1)*BATCH]
                vals=[e['slot'] for e in group if e['current']]
                for h,x in enumerate(changes([e['slot'] for e in group],vals)):
                    packets.append(report(t,case,block,h,x))
            a=[x for x in acks if (x['trial'],x['case'])==(t,case)]
            assert [(x['block'],x['phase']) for x in a]==list(divmod(i,3) for i in range(3*BLOCKS))
            assert all(x['replay_ns']>0 and x['label_ns']>0 for x in a)
            exact=counts(e['slot'] for e in rows if e['current'])
            assert exact==reference
            states,hits=replay(packets,sum(exact),t,case)
            ok=min(exact)>=R
            assert hits==[ok]*len(CODECS)
            match=[c for c in checks if (c['trial'],c['case'])==(t,case)]
            assert len(match)==1
            assert [match[0][k] for k in flags]==[1]*3+list(map(int,hits))
            assert tuple(states[0])==exact and sum(CODECS[2].q.unpack(states[2]))==sum(exact)
            if case=='short':
                assert CODECS[-1].verdict(states[-1],sum(exact)+1) and not ok
            timed=counts(e['slot'] for e in rows if e['current'] and e['end_ns']<=DEADLINE)
            ts=[e['end_ns'] for e in rows]
            w.writerow([t,case,sum(exact),min(exact),int(ok),int(sum(exact)>=R*D),1,
                        sum(timed),int(min(timed)>=R),*[quantile(ts,p) for p in (50,95,99,100)]])
    return out.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    text=analyze()
    assert text.encode()==(ROOT/'trace'/'cohorts.csv').read_bytes()
    print(text)
