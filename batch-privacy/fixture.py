# SPDX-License-Identifier: MIT
"""Three-service synthetic local certificate fixture with measured DER prices."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,PIPE
from batch import solve,budget_for,evaluate,independent_upper,independent_equal,F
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
    maxbudget=sum(max(c for _,c in s) for s in services)
    minbudget=sum(min(c for _,c in s) for s in services)
    solutions=[]
    for target in (F(1,2),F(3,4),F(4,5),F(8,9),F(1)):
        budget=budget_for(4,services,4,target)
        if budget is None:solutions.append(dict(target=str(target),budget=None));continue
        result=solve(4,services,budget,4)
        solutions.append(dict(target=str(target),budget=budget,score=str(result["value"]),
          masks=result["masks"],plans=[list(v) for v in result["plans"]],actual=[evaluate(4,services,w) for w in result["plans"]]))
    out=dict(openssl=version,root_key_algorithms=algs,rosters=rosters,leaf_public_key="ML-DSA-65",
       leaf_der_sizes=sizes,eligibility=matrices,checks=checks,accepted=accepted,expected_rejected=checks-accepted,
       all_cheap_budget=minbudget,all_cheap_score=str(solve(4,services,minbudget,4)["value"]),
       full_budget=maxbudget,full_score=str(solve(4,services,maxbudget,4)["value"]),
       product_upper=independent_upper(4,services,4)[0],equal_split=independent_equal(4,services,4),targets=solutions)
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
