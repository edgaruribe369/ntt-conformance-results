"""Boundary constructions and exact polynomial check for the Walsh lemma."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import product
import numpy as np
from audit import close, check, hamming

def sharp():
    # Use eight even representatives and attach phases only to odd partners.
    psi = hamming(0)
    for u in range(8):
        word = sum(((u&j).bit_count()%2) << (j-1) for j in range(1,8))
        assert psi[word] == 0.25
        psi[word ^ 127] *= 1j**(-u.bit_count())
    check(psi,1/8)
    # Verify the coefficient comparison by integer grid interpolation.
    # Subtract the product of the claimed quotient and a generic monic
    # cubic. Coefficients of t^4, t^3 and t^0 have degree <=2 in each input.
    for P,Q,R,s,d,C in product(range(-1,2),repeat=6):
        def mul(a,b):
            return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k)
                    for k in range(len(a)+len(b)-1)]
        f = mul([P,2*Q,R],[R*d,P+Q*s,-Q])
        f[2] -= C
        f[3] += C
        # The linear term of the cubic affects none of these three entries.
        m = mul([-d,0,-s,1],[C+P*R-2*Q*Q,-Q*R])
        assert f[3:] == m[3:]
        assert f[0]-m[0] == d*(C+2*(P*R-Q*Q))

def wheel():
    G = [98,69,74,84,104,81,63]
    low = []
    for a in range(1,128):
        b = 0
        for j,row in enumerate(G):
            if a>>j&1: b ^= row
        if (a|b).bit_count() <= 3: low.append((a,b))
    assert low==[(73,9),(82,18),(100,36)]
    state = []
    for x in range(128):
        edges = sum(((x>>j)&1)*(((x>>6)&1)+((x>>((j+1)%6))&1)) for j in range(6))
        state.append((-1)**edges/np.sqrt(128))
    V = np.array([state,[s*(-1)**((x&3).bit_count()) for x,s in enumerate(state)]]).T
    for i in range(7):
        v = np.moveaxis(V.reshape([2]*8),(7,i),(0,1)).reshape(4,64)
        close(v@v.T,np.eye(4)/2)

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable Python assertions')
    sharp()
    wheel()
    print('Sharp Hamming example, Walsh coefficients and independent-partner wheel passed.')
