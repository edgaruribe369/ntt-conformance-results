"""Verify all lost-pair effects directly on the seven-qubit memory."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np
from itertools import combinations, product

def encoding(x):
    state=np.zeros(128,complex)
    d=np.sqrt(1-8*x*x)
    for u in range(8):
        word=sum(((u&j).bit_count()%2)<<(j-1) for j in range(1,8))
        state[word]=np.sqrt(1+d)/4
        state[127-word]=np.sqrt(1-d)*(-1j)**u.bit_count()/4
    flip=state[::-1].conj()*np.array([(-1)**k.bit_count() for k in range(128)])
    return np.column_stack((state,flip))

def verify(x):
    code=encoding(x)
    np.testing.assert_allclose(code.conj().T@code,np.eye(2),atol=2e-12,rtol=0)
    err=0
    for i,j in combinations(range(1,8),2):
        # Slices at the lost indices, in 00,01,10,11 order.
        slices=np.moveaxis(code.reshape([2]*7+[2]),(7-i,7-j),(0,1)).reshape(4,32,2)
        gram=np.einsum('kmi,lmj->klij',slices.conj(),slices)
        prediction=np.zeros_like(gram)
        for k,(u,v) in enumerate(product([1,-1],repeat=2)):
            z=x*sum(s*np.exp(1j*(3-2*site.bit_count())*np.pi/4)
                    for site,s in [(i,u),(j,v)])
            prediction[k,k]=np.array([[1,z],[z.conjugate(),1]])/4
        err=max(err,np.max(np.abs(prediction-gram)))
    assert err<2e-12
    return err

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    xs=[1/m for m in (3,4,10,20,50,100,200,500,1000)]+[j/228 for j in range(1,77)]
    print("Maximum pair effect discrepancy across",len(xs)*21,"checks:",max(map(verify,xs)))
