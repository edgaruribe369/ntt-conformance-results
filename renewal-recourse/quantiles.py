# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact checks of residual feasibility, symmetry and quantile brackets."""
import json
from fractions import Fraction as F
from continuous import Bridge, require


def run():
    vals=sorted({F(n,d) for d in range(2,21) for n in range(1,d)}|
                {F(1,100),F(1,1000),F(1,10000),F(1,10**9),F(3,4)})
    legs=brackets=checks=0
    for s in vals:
        t=Bridge(s)
        M=1-t.R
        require(t.cdf(0)==0 and t.cdf(1)==M,'residual endpoints')
        prev=F(0)
        for i in range(101):
            x=F(i,100)
            f=t.cdf(x)
            require(prev<=f<=prev+F(1,100),'density outside [0,1]')
            require(f+t.cdf(min(1,1+s-x))>=M,'infeasible residual')
            prev=f
            legs+=1
            if i%5==0:
                lo,hi=t.right_bracket(x,24)
                require(hi-lo==F(1,2**24),'bracket width')
                require(t.cdf(1-hi)<=M-f<=t.cdf(1-lo),'target missed')
                if 0<f<M:
                    require(hi>=x-s, 'monotone repair violates cut')
                brackets+=1
        for i in range(17):
            for j in range(17):
                u,v=F(2*i+1,34),F(2*j+1,34)
                # Exclude exact cell walls of the measure-zero tie convention.
                if u%t.L==0 or (v+s)%t.L==0:
                    continue
                k=t.keep(u,v)
                require(0<=k<=1 and (not k or u<=v+s),'retained an infeasible pair')
                require(k==t.keep(1-v,1-u),'reflection')
                checks+=1
    return dict(slacks=len(vals),residual_cuts=legs,quantile_brackets=brackets,
                conditional_probabilities=checks)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
