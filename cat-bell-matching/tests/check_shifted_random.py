# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi

import numpy as np


def alternation(t):
    return sum((-1)**j*np.roll(t,-j) for j in range(5))


rng=np.random.default_rng(539)
counts=np.zeros(3,dtype=int)
h=pi/10
for _ in range(10000):
    epsilon=rng.uniform()
    concentration=rng.choice([.1,1,15,50,200,500])
    phi=rng.dirichlet([concentration]*5)*pi/2
    w=np.sqrt(1-epsilon*np.sin(phi)**2)
    w_h=np.sqrt(1-epsilon*np.sin(h)**2)
    H=np.sqrt((1+w_h)/5)
    C=1+2*H
    S=C+1
    loss=1-w
    loss_total=sum(loss)
    loss_uniform=5*(1-w_h)
    if loss_total>=1.11*loss_uniform:
        weights=1/S+alternation(loss)/(S*(S+loss_total))
        counts[0]+=1
    elif loss_total>=1.03*loss_uniform:
        weights=1/S+loss_uniform*alternation(loss)/(S*(S-1+w_h)*loss_total)
        counts[1]+=1
    else:
        x=-np.log(w)
        weights=1/(C+np.exp(-alternation(x)))
        counts[2]+=1
    adjacent=np.roll(weights,-1)
    eigen=(weights+adjacent)*(H+1/2)+np.sqrt((weights-adjacent)**2+4*weights*adjacent*w*w)/2
    assert np.max(eigen) <= 1+1e-14
    assert np.min(weights)>=0
    assert sum(weights) >= 5/(C+w_h)-1e-14
print('Profiles validated for large, intermediate, and small loss:', *counts)
