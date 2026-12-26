# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Emit a seven-qubit basis analyzer in OpenQASM 2 syntax. No backend calls.

Input pair twirls, measurement comparison and fresh randomness are separate.
Qubits 0..6 are numbered least significant first.
"""
from math import atan, sqrt
from fractions import Fraction
from rotations import TERMS


def adjoint(gates):
    inv={'s':'sdg','sdg':'s'}
    return [(inv.get(g,g),q,-a) for g,q,a in reversed(gates)]


def preparation(f):
    if not Fraction(1,2)<=f<1:
        raise ValueError('Cutoff must be in [1/2,1)')
    r=(4*f-1)/(2-2*f)
    t=sqrt(6/(136*(r+1/r-1)+565))
    w=(None,1,3,4,5,6)
    C=[('cx',(w[i],w[j]),0) for i,j in
       [(5,3),(3,4),(4,2),(2,3),(3,5),(2,1),(5,2),(1,4)]]
    C += [('sdg',(q,),0) for q in w[1:]]
    C += [('cz',(w[i],w[j]),0) for i,j in [(1,5),(2,4),(3,4)]]
    C += [('h',(w[i],),0) for i in (1,2,3,5)]
    C += [('cx',(w[5],w[4]),0)]
    def parity(*ids):
        return [('cx',(w[i],w[4]),0) for i in ids]
    def rot(axis,i,k,sg=1):
        _,d,a=TERMS[k-1]
        return [('r'+axis,(w[i],),sg*2*atan(a*t**d))]
    g=C+parity(2,3)+rot('z',4,8,-1)+rot('y',4,7)
    g+=parity(3,1)+rot('z',4,6)+parity(1,2)
    g+=rot('z',4,5)+rot('z',3,4)+rot('z',2,3)+rot('z',1,2)+rot('x',4,1)
    g+=adjoint(C)
    g+=[('cx',pair,0) for pair in [(1,0),(4,0),(3,2),(5,2),(6,2)]]
    g+=[('s',(1,),0),('s',(5,),0),('cz',(1,5),0)]
    g+=[('h',(j,),0) for j in range(7)]
    g+=[('cz',pair,0) for i in range(6) for pair in [(i,(i+1)%6),(i,6)]]
    return g


def analyzer(f,side):
    g=adjoint(preparation(f))
    if side=='bob':
        return g
    if side!='alice':
        raise ValueError('Unknown laboratory')
    return [({'s':'sdg','sdg':'s'}.get(op,op),q,-a if op in ('rx','rz') else a)
            for op,q,a in g]


def qasm(f,side):
    yield 'OPENQASM 2.0;'
    yield 'include "qelib1.inc";'
    yield 'qreg q[7];'
    yield 'creg c[7];'
    for op,q,a in analyzer(f,side):
        param=f'({float(a)!r})' if op.startswith('r') else ''
        yield op+param+' '+','.join(f'q[{i}]' for i in q)+';'
    yield 'measure q -> c;'


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cutoff',type=Fraction)
    parser.add_argument('side',choices=['alice','bob'])
    args=parser.parse_args()
    print(*qasm(args.cutoff,args.side),sep='\n')

