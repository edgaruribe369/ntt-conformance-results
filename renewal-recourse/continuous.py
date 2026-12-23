# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact geometry for the independent bridge model, no network or sampler.

Rationals specify cuts and coordinates. A quantile call returns a bracket.
Zero and full slack use the trivial policies in the text, outside this class.
"""
from fractions import Fraction as F
from recourse import optimum, require


class Bridge:
    def __init__(self,slack):
        self.s = F(slack)
        require(0 < self.s < 1,'need 0 < slack < 1')
        self.R,n = optimum(self.s)
        self.p = n+1
        self.L = (1+self.s)/self.p
        self.delta = self.s-self.L**2/2
        self.D = self.p-1 if self.delta>=0 else self.p+1
        self.adjust = 2*self.D*self.delta/self.L**2
        require(abs(self.adjust)<=1 and self.L>=self.s, 'invalid strip fraction')

    def shape(self,i):
        """Width in displacement at u is min(u/A,(L-u)/B), ignoring A=0."""
        require(1<=i<self.p, 'edge number')
        a = i-1 if self.delta >= 0 else self.p+1-i
        return a,self.D-a

    def keep(self,u,v):
        """Conditional probability of retaining both targets at old pair (u,v)."""
        z,w = F(u),F(v)+self.s
        require(0<=z<1 and 0<=F(v)<1,'old pair')
        i,j = z//self.L,w//self.L
        if i==j:
            return F(int(z<=w))
        if j!=i+1:
            return F(0)
        x,y = z-i*self.L,w-j*self.L
        baseline = F(int(y<=x))
        a,b = self.shape(i+1)
        d = y-x if self.delta>=0 else x-y
        if d>0 and a*d<=x and b*d<=self.L-x:
            return baseline + self.adjust
        return baseline

    def cdf(self,x):
        """Unnormalized CDF of the rejected left marginal through x."""
        x = F(x)
        require(0<=x<=1,'cut')
        k,r = divmod(x,self.L)
        # Each prior full cell has adjusted mass L²+delta, except that
        # the first loses a triangle below w=s.
        kept = k*(self.L**2+self.delta) - (self.s**2/2 if k else 0)
        kept += self.L*r
        if k==0:
            v = min(r,self.s)
            kept -= self.s*v - v*v/2
        if k==self.p-1:
            kept -= r*r/2
        else:
            a,b = self.shape(k+1)
            if a and r*self.D<=a*self.L:
                strip = r*r/(2*a)
            else:
                strip = self.L**2/(2*self.D) - (self.L-r)**2/(2*b)
            kept += self.adjust*strip
        return x-kept

    def right_bracket(self,u,steps=40):
        """Bracket Y when X=U=u and the old pair is rejected.

        This is a check of an ideal quantile, not a prescription to round
        a planned time. Quantized implementations can use recourse.plan.
        """
        require(type(steps) is int and steps>=1,'positive integer depth')
        target = 1-self.R-self.cdf(u)
        lo,hi = F(0),F(1)
        for _ in range(steps):
            mid = (lo+hi)/2
            if self.cdf(mid)<target:
                lo=mid
            else:
                hi=mid
        return 1-hi,1-lo
