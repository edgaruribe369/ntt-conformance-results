# SPDX-License-Identifier: MIT
"""Sizes are integers. Costs and tie-breaking are exact."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Model:
    n: int
    t: int
    a: int
    A: int
    c: int
    p: int
    floor: tuple=()

    def __post_init__(self):
        if not (1 <= self.t <= self.n and min(self.a, self.A) >= 0 and self.p >= self.c > 0):
            raise ValueError("unsupported parameters")

        if self.floor and (len(self.floor)!=self.n+1 or any(
                not 0<=u<=min(j,self.t) or (j>0 and u<self.floor[j-1])
                for j,u in enumerate(self.floor))):
            raise ValueError("invalid floor")

    def quota(self,j):
        return max(j-self.d, self.floor[j] if self.floor else 0)

    @property
    def d(self):
        return self.n-self.t

    def base(self,j):
        return self.a+self.A*j+self.c*self.t+(self.p-self.c)*self.quota(j)

    def cost(self,i,j):
        if not 0 <= i < j <= self.n:
            raise ValueError("transition must move forward")
        return self.base(j)+self.c*max(0,self.quota(j)-i)

    def greedy(self,limit,h=None):
        """Minimum steps, and minimum total if A>=c. Return None for infeasibility."""
        h=self.n if h is None else h
        if h<1 or limit<self.cost(self.n-1,self.n):
            return None
        route=[self.n]
        while route[-1]:
            j=route[-1]
            slack=limit-self.base(j)
            i=max(0,j-h,self.quota(j)-slack//self.c)
            if slack<0 or i>=j:
                return None
            route.append(i)
        return tuple(reversed(route))

    def optimum(self,limit,h=None,weights=None):
        """Exact DP, positive weights indexed from the last file backwards."""
        h=self.n if h is None else h
        if weights is None:
            weights=(1,)*self.n
        if len(weights)<self.n or min(weights)<=0:
            raise ValueError("supply at least n positive weights")
        best=None
        level={self.n:(0,(self.n,))}
        for k in range(self.n):
            nxt={}
            for j,(s,path) in level.items():
                for i in range(max(0,j-h),j):
                    edge=self.cost(i,j)
                    if edge<=limit:
                        x=(s+edge*weights[k],(i,)+path)
                        if i not in nxt or x<nxt[i]:
                            nxt[i]=x
            if not nxt:
                break
            if 0 in nxt and (best is None or nxt[0]<best):
                best=nxt[0]
            level=nxt
        return best

    def report(self,path):
        sizes=[self.cost(i,j) for i,j in zip(path,path[1:])]
        return dict(path=path,files=sizes,peak=max(sizes),total=sum(sizes))
