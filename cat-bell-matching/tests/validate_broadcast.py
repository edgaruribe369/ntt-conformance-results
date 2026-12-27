# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import product

import numpy as np


def marginal(a, b, n, j):
    keep = [j, n]
    return [np.moveaxis(v.reshape((2,)*n+(-1,)), keep, [0, n]).reshape(2,-1)
            for v in (a,b)]


def construct(c, t):
    n = len(c)
    total = sum(abs(c)**2)
    remaining = 1-total
    words = list(product((0,1),repeat=n))
    environment_size = 1+len(words)
    zero, one = np.zeros((2**n,environment_size),complex), np.zeros((2**n,environment_size),complex)
    zero[0,0]=1
    for j, value in enumerate(c):
        one[2**(n-1-j),0]=value.conjugate()
    if remaining > 1e-14:
        probabilities = np.clip((t-abs(c)**2)/remaining,0,1)
        for w, word in enumerate(words):
            probability = np.prod(np.where(np.asarray(word),probabilities,1-probabilities))
            one[w,w+1] = np.sqrt(remaining*probability)
    return zero,one


def test_regions(rng):
    count=0
    for n in range(1,8):
        for i in range(20):
            c = rng.normal(size=n)+1j*rng.normal(size=n)
            total = (0,1,rng.uniform())[i%3]
            c *= np.sqrt(total)/np.linalg.norm(c)
            t = abs(c)**2+(1-total)*rng.uniform(size=n)
            zero,one=construct(c,t)
            assert abs(np.vdot(zero,one)) < 2e-14
            assert abs(np.linalg.norm(zero)-1) < 2e-14
            assert abs(np.linalg.norm(one)-1) < 2e-14
            for j in range(n):
                a,b=marginal(zero,one,n,j)
                assert np.max(abs(a@a.conj().T - np.diag([1,0]))) < 2e-14
                assert np.max(abs(a@b.conj().T - [[0,c[j]],[0,0]])) < 2e-14
                assert np.max(abs(b@b.conj().T - np.diag([1-t[j],t[j]]))) < 2e-14
                count+=1
    print(count, 'asymmetric marginals obtained by full state construction')


def test_outer_limits(rng):
    count=0
    for n in range(1,8):
        for _ in range(20):
            zero=np.zeros((2**n,3))
            zero[0,0]=1
            one=rng.normal(size=zero.shape)+1j*rng.normal(size=zero.shape)
            one[0,0]=0
            one/=np.linalg.norm(one)
            t,c=[],[]
            for j in range(n):
                a,b=marginal(zero,one,n,j)
                t.append((b@b.conj().T)[1,1].real)
                c.append(abs((a@b.conj().T)[0,1])**2)
            mass=sum(c)
            assert mass <= 1+2e-14
            assert np.min(np.subtract(t,c)) >= -2e-14
            assert np.max(np.subtract(t,c)) <= 1-mass+2e-14
            count+=n
    print(count, 'random joint-channel marginals satisfy necessary bounds')


if __name__ == '__main__':
    rng = np.random.default_rng(143)
    test_regions(rng)
    test_outer_limits(rng)
