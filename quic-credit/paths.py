"""Pre-feedback UDP accounting, not packets observed on a network."""
# SPDX-License-Identifier: MIT
from csv import writer,DictReader
import sys

def ceil(n,d):
    return (n+d-1)//d

def initial(body,m,required=0):
    k=max(ceil(body,m-49),ceil(required,m))
    return max(k*1200,body+49*k,required)

def tlv(n):
    return n+2+(0 if n<128 else (n.bit_length()+7)//8)

def cert(rest,spki,signature):
    return tlv(tlv(rest+spki+13)+13+tlv(1+signature))

def scenarios():
    with open('inputs/metadata.csv') as f:
        meta=list(DictReader(f))
    with open('flights.csv') as f:
        for row in DictReader(f):
            alg=row.pop('algorithm')
            v={k:int(x) for k,x in row.items()}
            assert v['CH']==1377 and v['SH']==1178
            assert v['Certificate']==8+5*(1+v['intermediate'])+v['leaf']+v['issuer']
            framing=v['EE']+v['CV']+v['Finished']
            yield 'local',alg,v['intermediate'],v['CH'],v['SH'],framing+v['Certificate']
            for t in meta:
                roles=['leaf_rest']+(['issuer_rest'] if v['intermediate'] else [])
                chain=sum(5+cert(int(t[key]),v['spki'],v['CV']-8) for key in roles)
                yield t['label'],alg,v['intermediate'],v['CH'],v['SH'],framing+8+chain

def paths():
    profiles=list(scenarios())
    for m in range(1200,1473):
        for label,alg,inter,ch,sh,hand in profiles:
            base=initial(ch,m)
            server=initial(sh+5,m)+hand+50*ceil(hand,m-50)
            need=initial(ch,m,ceil(server,3)) if server<=10*m else None
            assert need is None or base<=need<=10*m
            yield m,label,alg,inter,base,server,need

if __name__=='__main__':
    w=writer(sys.stdout,lineterminator='\n')
    w.writerow('M label algorithm intermediate base server need'.split())
    w.writerows(paths())
