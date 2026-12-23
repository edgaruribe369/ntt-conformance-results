# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local verification timing for inert 128-byte records, no network or saved keys."""
from time import perf_counter_ns, get_clock_info
import platform
from statistics import median
import json
import cryptography
from cryptography.hazmat.backends.openssl.backend import backend
from cryptography.hazmat.primitives.asymmetric import mldsa,ed25519


def sample():
    private=[ed25519.Ed25519PrivateKey.generate(),mldsa.MLDSA65PrivateKey.generate()]
    keys=[p.public_key() for p in private]
    rows=[]
    for i in range(1024):
        data=(b'local-timing-v1'+i.to_bytes(8,'big')).ljust(128,b'\x00')
        rows.append((data,[p.sign(data) for p in private]))
    sizes=[len(s) for s in rows[0][1]]
    if sizes!=[64,3309] or any([len(sig) for sig in sigs]!=sizes for _,sigs in rows):
        raise ArithmeticError('unexpected size')
    labels=['Ed25519','ML-DSA-65','two_sequential']
    history=[[] for _ in labels]
    for round_id in range(-1,6):
        for shift in range(3):
            m=(shift+round_id)%3
            times=[]
            for msg,(s0,s1) in rows:
                if m==0:
                    t=perf_counter_ns()
                    keys[0].verify(s0,msg)
                elif m==1:
                    t=perf_counter_ns()
                    keys[1].verify(s1,msg)
                else:
                    t=perf_counter_ns()
                    keys[0].verify(s0,msg)
                    keys[1].verify(s1,msg)
                times.append(perf_counter_ns()-t)
            if round_id>=0:
                history[m].append(times)
    result={}
    for i,name in enumerate(labels):
        ts=sorted(t for r in history[i] for t in r)
        result[name]=dict(signature_bytes=[*sizes,sum(sizes)][i],samples=len(ts),
                          median_ns=median(ts),p95_ns=ts[(95*len(ts)+99)//100-1],
                          round_medians_ns=[median(v) for v in history[i]],
                          at_most_40us=sum(t<=40000 for t in ts),
                          at_most_60us=sum(t<=60000 for t in ts))
    return dict(platform=platform.machine(),python=platform.python_version(),
                provider=backend.openssl_version_text(),cryptography=cryptography.__version__,
                timer_resolution_s=get_clock_info('perf_counter').resolution,
                record_bytes=128,results=result)


if __name__=='__main__':
    print(json.dumps(sample(),indent=2))
