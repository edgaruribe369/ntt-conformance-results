"""Exhaust all assigned orthogonal phase classes on the Hamming origin."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations,product
from fractions import Fraction
from collections import Counter

H=[[(-1)**((u&j).bit_count()) for j in range(1,8)] for u in range(8)]


def classify(n):
    counts=Counter()
    for A in combinations(range(7),n):
        for signs in product([-1,1],repeat=7):
            x=[sum(sig*W[j] for j,sig in enumerate(signs) if j in A) for W in H]
            y=[sum(sig*W[j] for j,sig in enumerate(signs) if j not in A) for W in H]
            rhs=[7-i*i-j*j for i,j in zip(x,y)]
            a=Fraction(sum(i*r for i,r in zip(x,rhs)),16*n)
            b=Fraction(sum(j*r for j,r in zip(y,rhs)),16*(7-n))
            if all(2*(a*i+b*j)==r for i,j,r in zip(x,y,rhs)):
                counts[a*a+b*b]+=1
    return counts

if __name__=='__main__':
    for n in (1,2,3):
        print(n,classify(n))
