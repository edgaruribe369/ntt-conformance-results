# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Defensive source-extraction conformance with public normalized inputs."""
from ctypes import CDLL, POINTER, c_int, c_uint, c_uint16, c_uint32
from itertools import product
from hashlib import sha256
from pathlib import Path
from random import Random
from math import gcd
import argparse,json,platform

Q,N=3329,256
MAX_X=2*(Q-1)**2
ARR=c_uint16*N
ROOT=Path(__file__).resolve().parent
GAMMA=[pow(17,2*int(f'{i:07b}'[::-1],2)+1,Q) for i in range(N//2)]


def ref(a,b):
    """Degree-two schoolbook convolution, then reduce X^2 to gamma."""
    out=[]
    for j,gamma in enumerate(GAMMA):
        c=[0,0,0]
        for s,t in product(range(2),repeat=2):
            c[s+t]+=a[2*j+s]*b[2*j+t]
        out += [(c[0]+gamma*c[2])%Q,c[1]%Q]
    return out


def vector(local):
    a,b=[],[]
    for x,y,z,w in local:
        a.extend((x,y));b.extend((z,w))
    assert len(a)==len(b)==N
    return a,b


def compare(f,a,b):
    out=ARR()
    assert f(out,ARR(*a),ARR(*b))==1
    expected=ref(a,b)
    got=list(out)
    assert all(0<=x<Q for x in got)
    assert got==expected
    return len(got)


def run(so):
    lib=CDLL(str(so.resolve()))
    lib.fixture_mul.argtypes=[POINTER(c_uint16)]*3
    lib.fixture_mul.restype=c_int
    lib.fixture_root.argtypes=[c_uint]
    lib.fixture_root.restype=c_uint16
    lib.fixture_check_reduce_once.argtypes=[]
    lib.fixture_check_reduce_once.restype=c_uint32
    lib.fixture_check_reduce.argtypes=[]
    lib.fixture_check_reduce.restype=c_uint32
    assert [lib.fixture_root(i) for i in range(N//2)]==GAMMA
    assert lib.fixture_check_reduce_once()==2**32-1
    assert lib.fixture_check_reduce()==2**32-1

    p2=[(1,1,1,1),(1,2,1,3)]
    features=lambda t:[t[0]*t[2]%Q,t[0]*t[3]%Q,t[1]*t[2]%Q,t[1]*t[3]%Q]
    f2=[features(t) for t in p2]
    def determinant(cols):
        i,j=cols
        return (f2[0][i]*f2[1][j]-f2[0][j]*f2[1][i])%Q
    de,do=determinant([0,3]),determinant([1,2])
    assert de==5 and do==Q-1 and gcd(de*do,Q)==1
    # Four equally vectorized basis probes under block locality and
    # bilinearity, without the more specific support promise.
    p4=[(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1)]
    assert [features(t) for t in p4]==[[int(i==j) for j in range(4)] for i in range(4)]
    # Purely abstract support-control polynomial, not a modified library:
    # a0*b0 + a0*b1 - 2*a1*b0 is invisible to the two-point design but
    # visible to the 4-basis design if the specific support promise is absent.
    residual=lambda t:sum(x*y for x,y in zip(features(t),[1,1,-2,0]))%Q
    assert [residual(t) for t in p2]==[0,0]
    assert [residual(t) for t in p4]==[1,1,Q-2,0]
    counts={}
    def test(name,inputs):
        cases=coords=0
        for a,b in inputs:
            coords+=compare(lib.fixture_mul,a,b)
            cases+=1
        counts[name]={'full_vector_calls':cases,'coordinates_compared':coords}
    test('conditional_two_probe',(vector([t]*(N//2)) for t in p2))
    test('block_local_four_probe',(vector([t]*(N//2)) for t in p4))
    # Across the 625 vectors, each of 128 blocks sees every 5^4 tuple,
    # with varied simultaneous neighbor inputs rather than uniform blocks.
    boundary=list(product([0,1,2,Q-2,Q-1],repeat=4))
    test('exhaustive_boundary_alphabet',(vector([boundary[(i+j)%len(boundary)] for j in range(N//2)]) for i in range(len(boundary))))
    rng=Random(20261224)
    test('seeded_normalized_vectors',(([rng.randrange(Q) for _ in range(N)],[rng.randrange(Q) for _ in range(N)]) for i in range(1024)))
    return {'roots_compared':128,'reduce_once_exhaustive_input_count':2*Q,
            'reduce_exhaustive_input_count':MAX_X+1,'probe_determinants_mod_q':[de,do],
            'basis_probe_feature_rank':4,'abstract_support_control':{'two':[residual(t) for t in p2],'four':[residual(t) for t in p4]},
            'multiplication_tests':counts,'total_full_vector_calls':sum(x['full_vector_calls'] for x in counts.values()),
            'total_coordinates_compared':sum(x['coordinates_compared'] for x in counts.values())}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--build',action='append',nargs=2,required=True,metavar=('LABEL','PATH'))
    a=p.parse_args()
    hashes={str(f.relative_to(ROOT)):sha256(f.read_bytes()).hexdigest() for f in sorted((ROOT/'upstream').glob('*')) if f.name!='provenance.json'}
    hashes['harness.c']=sha256((ROOT/'harness.c').read_bytes()).hexdigest()
    hashes['verify.py']=sha256((ROOT/'verify.py').read_bytes()).hexdigest()
    M=(2**24)//Q;delta=2**24-M*Q
    assert MAX_X*delta<Q*2**24
    result={'scope':'unmodified OpenSSL 3.5.10 scalar_mult source/helper extraction in standalone harness; normalized public inputs; not linked OpenSSL binary, security proof, or benchmark',
            'field_q':Q,'vector_degree':N,'barrett':{'shift':24,'multiplier':M,'remainder':delta,'max_reduce_argument':MAX_X,'max_uint64_product':MAX_X*M,
            'quotient_error_numerator':MAX_X*delta,'quotient_error_denominator':Q*2**24},
            'seed':20261224,'machine_arch':platform.machine(),'input_sha256':hashes,
            'builds':{}}
    for label,path in a.build:
        result['builds'][label]=run(Path(path))
    print(json.dumps(result,indent=2))
