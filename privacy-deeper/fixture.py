# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
# Adapted from batch-privacy/fixture.py, same license.
"""Three-service synthetic local certificate fixture with measured DER prices."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,PIPE
from planner import *
from itertools import product
import json

def main():
    algs=["ML-DSA-44","ML-DSA-65","ML-DSA-87","EC"]
    rosters=((0,1,3),(1,2,3),(0,2,3))
    services=[];matrices=[];sizes=[];checks=0;accepted=0
    with TemporaryDirectory(dir=".") as folder:
        p=Path(folder)
        def invoke(*args,require=True):
            r=run(["openssl",*args],cwd=p,stdout=PIPE,stderr=PIPE,text=True)
            if require and r.returncode!=0:raise RuntimeError(r.stderr)
            return r
        version=invoke("version").stdout.strip()
        for j,alg in enumerate(algs):
            args=["genpkey","-algorithm",alg,"-out",f"root{j}.key"]
            if alg=="EC":args+=["-pkeyopt","ec_paramgen_curve:P-256"]
            invoke(*args)
            invoke("req","-new","-x509","-key",f"root{j}.key","-days","2",
                   "-subj",f"/CN=Batch synthetic root {j}","-out",f"root{j}.pem",
                   "-addext","basicConstraints=critical,CA:TRUE",
                   "-addext","keyUsage=critical,keyCertSign,cRLSign","-addext","subjectKeyIdentifier=hash")
        for i in range(4):
            (p/f"trust{i}.pem").write_bytes(b"".join((p/f"root{j}.pem").read_bytes() for j in range(4) if i!=j))
        for t,roster in enumerate(rosters):
            host=f"batch-{t}.invalid"
            invoke("genpkey","-algorithm","ML-DSA-65","-out",f"leaf{t}.key")
            invoke("req","-new","-key",f"leaf{t}.key","-subj",f"/CN={host}","-out",f"leaf{t}.csr")
            (p/"leaf.ext").write_text(f"basicConstraints=critical,CA:FALSE\nkeyUsage=critical,digitalSignature\nextendedKeyUsage=serverAuth\nsubjectAltName=DNS:{host}\n")
            ss=[];rows=[[] for _ in range(4)];prices=[]
            for j in roster:
                leaf=f"leaf{t}-{j}"
                invoke("x509","-req","-in",f"leaf{t}.csr","-days","1","-CA",f"root{j}.pem","-CAkey",f"root{j}.key","-set_serial",str(100+4*t+j),"-extfile","leaf.ext","-out",leaf+".pem")
                invoke("x509","-in",leaf+".pem","-outform","DER","-out",leaf+".der")
                size=(p/(leaf+".der")).stat().st_size;mask=0
                for i in range(4):
                    r=invoke("verify","-no-CAfile","-no-CApath","-no-CAstore","-trusted",f"trust{i}.pem","-purpose","sslserver","-verify_hostname",host,leaf+".pem",require=False)
                    good=r.returncode==0
                    assert good==(i!=j),(i,j,r.stderr)
                    if good:assert ": OK" in r.stdout
                    else:assert "unable to get local issuer certificate" in r.stderr
                    mask|=int(good)<<i;rows[i].append(int(good));checks+=1;accepted+=int(good)
                ss.append((mask,size));prices.append(size)
            services.append(ss);sizes.append(prices);matrices.append(rows)
    costs=sorted({sum(services[t][j][1] for t,j in enumerate(plan))
                  for plan in product(*(range(len(s)) for s in services))})
    solutions=[]
    for budget in costs:
        a=full_cover(4,services,budget,4)
        scores=[flow(4,services,windows(3,w),budget,4) for w in (1,2,3)]
        for w,r in enumerate(scores,1):
            exact=direct(4,services,windows(3,w),budget,4)
            assert exact["exact"]==r["exact"] and r["exact"] is not None
        assert scores[-1]["exact"]==a["exact"]
        solutions.append(dict(budget=budget,joint=a,scope_results=scores))
    out=dict(openssl=version,root_key_algorithms=algs,rosters=rosters,leaf_public_key="ML-DSA-65",
             leaf_der_sizes=sizes,eligibility=matrices,checks=checks,accepted=accepted,
             expected_rejected=checks-accepted,budget_sweep=solutions)
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
