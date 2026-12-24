# SPDX-License-Identifier: MIT
"""Offline synthetic certificate-chain validation; no sockets or retained keys."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,PIPE
from planner import optimal
from oracles import observable
import json

def main():
    algs=["ML-DSA-44","ML-DSA-65","ML-DSA-87","EC"]
    with TemporaryDirectory(dir=".") as folder:
        p=Path(folder)
        def invoke(*args,require=True):
            r=run(["openssl",*args],cwd=p,stdout=PIPE,stderr=PIPE,text=True)
            if require and r.returncode!=0:raise RuntimeError(r.stderr)
            return r
        def makekey(name,alg):
            args=["genpkey","-algorithm",alg,"-out",name]
            if alg=="EC":args+=["-pkeyopt","ec_paramgen_curve:P-256"]
            invoke(*args)
        makekey("leaf.key","ML-DSA-65")
        invoke("req","-new","-key","leaf.key","-subj","/CN=fixture.invalid","-out","leaf.csr")
        (p/"leaf.ext").write_text("basicConstraints=critical,CA:FALSE\nkeyUsage=critical,digitalSignature\nextendedKeyUsage=serverAuth\nsubjectAltName=DNS:fixture.invalid\n")
        sizes=[]
        for j,alg in enumerate(algs):
            makekey(f"root{j}.key",alg)
            invoke("req","-new","-x509","-key",f"root{j}.key","-days","2",
                "-subj",f"/CN=Local synthetic root {j}","-out",f"root{j}.pem",
                "-addext","basicConstraints=critical,CA:TRUE",
                "-addext","keyUsage=critical,keyCertSign,cRLSign",
                "-addext","subjectKeyIdentifier=hash")
            invoke("x509","-req","-in","leaf.csr","-days","1",
                "-CA",f"root{j}.pem","-CAkey",f"root{j}.key",
                "-set_serial",str(100+j),"-extfile","leaf.ext","-out",f"leaf{j}.pem")
            invoke("x509","-in",f"leaf{j}.pem","-outform","DER","-out",f"leaf{j}.der")
            sizes.append((p/f"leaf{j}.der").stat().st_size)
        A=[]
        for i in range(4):
            (p/"trust.pem").write_bytes(b"".join((p/f"root{j}.pem").read_bytes()
                                              for j in range(4) if i!=j))
            row=[]
            for j in range(4):
                r=invoke("verify","-no-CAfile","-no-CApath","-no-CAstore",
                      "-trusted","trust.pem","-purpose","sslserver",
                      "-verify_hostname","fixture.invalid",f"leaf{j}.pem",require=False)
                if i!=j:assert r.returncode==0 and ": OK" in r.stdout,r.stderr
                else:assert r.returncode!=0 and "unable to get local issuer certificate" in r.stderr,r.stderr
                row.append(int(r.returncode==0))
            A.append(row)
        assert A==[[int(i!=j) for j in range(4)] for i in range(4)]
        s,_,_=optimal(A,4)
        assert str(s)=="12/13"
        v=observable(A,4,.01)
        assert abs(v-.03)<1e-8
        print(json.dumps({"openssl":invoke("version").stdout.strip(),
                "root_key_algorithms":algs,"leaf_public_key":"ML-DSA-65",
                "leaf_der_sizes":sizes,"validation_matrix":A,
                "successful_checks":12,"expected_rejections":4,
                "report_only_E4":str(s),"joint_transcript_E4_delta_0.01":round(v,8)},indent=2))

if __name__=="__main__":main()
