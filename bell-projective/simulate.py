# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local unitary check. Reads only the simple gate syntax emitted by gates.py."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction
import re
from gates import qasm
from rotations import build, linear, G, L, R, sign

X=np.eye(2)[::-1]
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
H=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
S=np.diag([1.,1j])


def unitary(lines):
    assert lines[:4]==['OPENQASM 2.0;', 'include "qelib1.inc";','qreg q[7];','creg c[7];']
    assert lines[-1]=='measure q -> c;'
    gates=rotations=0
    mat=np.eye(128,dtype=complex)
    rows=np.arange(128)
    for cmd in lines[4:-1]:
        op,param,args=re.fullmatch(r'([a-z]+)(?:\(([^()]*)\))? (.*);',cmd).groups()
        q=[int(re.fullmatch(r'q\[([0-6])\]',w).group(1)) for w in args.split(',')]
        if op in ('cx','cz'):
            gates+=1
            i,j=q
            if op=='cx':
                mat=mat[rows^(((rows>>i)&1)<<j)]
            else:
                mat[((rows>>i)&(rows>>j)&1)==1]*=-1
        else:
            if op.startswith('r'):
                rotations+=1
                t=float(param)/2
                A=np.cos(t)*np.eye(2)-1j*np.sin(t)*{'rx':X,'ry':Y,'rz':Z}[op]
            else:
                A={'h':H,'s':S,'sdg':S.conj()}[op]
            lo=rows[(rows>>q[0])&1==0]
            ix=np.array([lo,lo+(1<<q[0])])
            mat[ix]=np.einsum('ij,jkl->ikl',A,mat[ix])
    assert (gates,rotations)==(48,8)
    return mat


def target(f):
    r=(4*f-1)/(2-2*f)
    t=float(6/(136*(r+1/r-1)+565))**.5
    v=np.zeros(128,dtype=complex)
    for d,row in enumerate(build()):
        for j,x in row.items():
            v[j%128]+=x*t**d
    v/=np.linalg.norm(v)
    W=np.zeros((128,128),complex)
    for x in range(128):
        j=sum(((x>>a)&1)<<i for i,a in enumerate([1,3,4,5,6]))
        for k in range(32):
            W[(x&5)^linear(j^k,R),x]=1j**((34&linear(j^k,R)).bit_count()%2)*v[linear(k,R)]*sign(linear(j,L)&k)
    U=np.array([[sign(i&j) for j in range(128)] for i in range(128)])/np.sqrt(128)
    for i in range(128):
        U[i]*=(-1)**(sum((i&g).bit_count() for j,g in enumerate(G) if i>>j&1)//2)
    return U@W


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    for f in map(Fraction,['1/2','7/10','9/10','99/100']):
        V=target(f)
        for side,W in [('bob',V),('alice',V.conj())]:
            A=unitary(list(qasm(f,side)))
            residual=np.linalg.norm(A@W-np.eye(128))
            print(f,side,'Frobenius residual',residual)
            assert residual<1e-11

