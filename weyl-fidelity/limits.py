"""Guaranteed copy counts and catalogue sizes in the paper's measurement model."""
# SPDX-License-Identifier: MIT
from fractions import Fraction as Q
from math import prod
from score import decomposition

def limits(d,m,b,epsilon=Q(1,100),alpha=Q(1,20)):
    factors=list(decomposition(d))
    if type(m)!=int or m<1 or type(b)!=int or b<2 or d%b:
        raise ValueError("require m >= 1 and b > 1 dividing d")
    epsilon,alpha=Q(epsilon),Q(alpha)
    if not (0<epsilon<1 and 0<alpha<1):
        raise ValueError("expected epsilon and alpha strictly between zero and one")
    q=factors[0][0]**m
    count=prod(h**m+(h//p)**m for p,h in factors)
    width=Q(1,2**(len(list(decomposition(b)))-1)*b**m)
    rate=1-q*epsilon/(1+q)
    lo,hi=0,1
    while rate**hi>alpha:
        lo,hi=hi,2*hi
    while hi-lo>1:
        k=(hi+lo)//2
        if rate**k<=alpha: hi=k
        else: lo=k
    assert rate**hi<=alpha<rate**(hi-1)
    return q,count,width,hi

if __name__=='__main__':
    from argparse import ArgumentParser
    p=ArgumentParser(description=__doc__)
    p.add_argument('d',type=int)
    p.add_argument('m',type=int)
    p.add_argument('--block',type=int)
    p.add_argument('--epsilon',type=Q,default=Q(1,100))
    p.add_argument('--alpha',type=Q,default=Q(1,20))
    args=p.parse_args()
    try:
        q,k,w,n=limits(args.d,args.m,args.d if args.block is None else args.block,
                       args.epsilon,args.alpha)
    except ValueError as error:
        p.error(str(error))
    print('q',q,'minimum catalogue',k,'missing-block width',w)
    print('copies for perfect-completeness test with full catalogue',n)
