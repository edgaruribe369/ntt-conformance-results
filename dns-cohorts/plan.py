"""Exact joint target over V >= max(R,T), for staggered hot caches."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from fractions import Fraction
from inverse import mean_bound,excess_bound
from phase import predict

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument("R",type=int,help="publication interval in ticks")
    p.add_argument("T",type=int,help="TTL in ticks and number of seeds")
    p.add_argument("mean",type=Fraction,help="minimum mean interval")
    p.add_argument("peak",type=int,help="maximum simultaneous count")
    a=p.parse_args()
    R,T=a.R,a.T
    if not (R>=1 and 1<=a.peak<=T and 0<a.mean<=T):
        p.error("R,T must be positive. Targets must be positive and at most T.")
    V=max(mean_bound(R,T,a.mean),excess_bound(R,T,a.peak))
    def passes(v):
        mu,P=predict(R,T,v)
        return mu>=a.mean and P<=a.peak
    assert passes(V) and (V==max(R,T) or not passes(V-1))
    print("minimum V",V)
    print("resulting mean and peak",*predict(R,T,V))
