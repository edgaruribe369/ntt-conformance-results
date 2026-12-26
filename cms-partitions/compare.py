"""Offline group-size comparison. Does not accept messages, addresses or keys."""
# SPDX-License-Identifier: MIT
import argparse
from fractions import Fraction
from plan import OLD,NEW,LIMIT,choose,metrics,groups

def compare(n,p,a):
    if type(n) is not int or type(p) is not int or not (1<=n<=39 and 1<=p<=LIMIT):
        raise ValueError('expected 1..39 recipients and 1..1048576 payload bytes')
    a=Fraction(a)
    if not 0<a<=16:
        raise ValueError('upload price must be above zero and at most 16')
    totals={}
    for label,m in [('inherited',choose(n,OLD,p,a)),('approximate',choose(n,NEW,p,a,True)),
                    ('retuned',choose(n,NEW,p,a))]:
        up,down,other=metrics(n,m,NEW,p)
        totals[label]=(m,groups(n,m),up,down,other,a*up+down)
    return totals

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('recipients',type=int)
    parser.add_argument('payload_bytes',type=int)
    parser.add_argument('upload_price',type=Fraction)
    args=parser.parse_args()
    try:
        result=compare(args.recipients,args.payload_bytes,args.upload_price)
    except ValueError as exc:
        parser.error(str(exc))
    print('All plans charged as ML-KEM-768. Require mutual identifier visibility.')
    for label,(m,plan,u,d,e,c) in result.items():
        print(label,'groups',m,'(size, count)',plan,'upload',u,'download',d,
              'other identifier appearances',e,'weighted cost',c)
    saving=1-result['retuned'][-1]/result['inherited'][-1]
    print('Modeled reduction vs inherited',format(float(saving),'.6%'))
