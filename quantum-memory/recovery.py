"""Local algebra checks for the two-parameter comparison. SPDX-License-Identifier: MIT"""
import numpy as np

def check():
    rng = np.random.default_rng(4944)
    atol=1e-11
    trials=0
    certs=0
    for d in [2,3,5,8]:
        for e in [1,2,3,4,6]:
            for _ in range(30):
                m = rng.standard_normal((d*e,2)) + 1j*rng.standard_normal((d*e,2))
                A,B = np.linalg.qr(m)[0].T.reshape(2,d,e)
                U = np.linalg.svd(A,full_matrices=True)[0]
                P,Q=U[:,:e],U[:,e:]
                C=A@B.conj().T
                L,s,R=np.linalg.svd(P.conj().T@C@Q,full_matrices=True)
                r=s.sum()
                b=np.linalg.norm(Q.conj().T@B)**2
                assert 0<=r*r<=b+atol and b<=1+atol
                J=np.zeros((2,d,d),complex)
                J[0,:P.shape[1],:]=L.conj().T@P.conj().T
                J[1,:Q.shape[1],:]=R@Q.conj().T
                assert np.linalg.norm(J.reshape(2*d,d).conj().T@J.reshape(2*d,d)-np.eye(d))<atol
                M=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
                def decoded(X):
                    N=np.einsum('rai,rs,sbi->ab', (A,B),X,np.conj((A,B)))
                    return np.einsum('iea,ab,jeb->ij',J,N,np.conj(J))
                Z=np.diag([1,-1])
                twirled=(decoded(M)+Z@decoded(Z@M@Z)@Z)/2
                T=np.array([[M[0,0]+(1-b)*M[1,1],r*M[0,1]],[r*M[1,0],b*M[1,1]]])
                assert np.linalg.norm(twirled-T)<atol
                trials+=1
                if r*r+b<=1:
                    V=np.zeros((2,2,2,3))
                    V[0,0,0,0]=1
                    V[1,1,0,0]=V[1,0,1,0]=r
                    V[1,1,1,1]=np.sqrt(max(0,b-r*r))
                    V[1,0,0,2]=np.sqrt(max(0,1-b-r*r))
                    assert np.linalg.norm(np.einsum('raij,rs,sbij->ab',V,M,V)-T)<atol
                    assert np.linalg.norm(np.einsum('riaj,rs,sibj->ab',V,M,V)-T)<atol
                    certs+=1
    print('random isometry decoder checks',trials,'symmetric extensions',certs)
if __name__=='__main__':
    check()
