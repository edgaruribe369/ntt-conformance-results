# SPDX-License-Identifier: MIT
"""Disposable local HSS fixtures verifying exact consumption and holdback."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
from planner import flat_delayed

def run(demo):
    h=32
    x,y,r=flat_delayed(4,1,h,61,2)
    assert x==[1,1,1,0] and y==[31,30,0,0] and r==[1,2,32,0]
    lms_sig=4+4+32*68+4+32*5
    lms_pub=56
    with TemporaryDirectory() as t:
        folder=Path(t)
        def invoke(*args):
            return subprocess.run([str(demo),*args],cwd=folder,check=True,
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT).stdout
        def sign(i,first,count):
            if not count: return
            key=f"key-{i}"
            names=[]
            for j in range(first,first+count):
                name=f"fixture-{i}-{j:03}.bin"
                (folder/name).write_bytes(f"Disposable local HSS fixture {i} {j}".encode())
                names.append(name)
            invoke("sign",key,*names)
            out=invoke("verify",key,*names).decode(errors="replace")
            for j,name in enumerate(names,first):
                assert f"Verifying {name}\n    Signature verified" in out
                body=(folder/(name+".sig")).read_bytes()
                assert len(body)==4+2*lms_sig+lms_pub
                assert int.from_bytes(body[:4],"big")==1
                root=int.from_bytes(body[4:8],"big")
                leaf=int.from_bytes(body[4+lms_sig+lms_pub:8+lms_sig+lms_pub],"big")
                assert (root,leaf)==divmod(j,h)
            assert "Signature NOT verified" not in out
        for i,a in enumerate(x):
            if a: invoke("genkey",f"key-{i}","5/4,5/4:2000")
            sign(i,0,y[i])
        print("Verified early signatures:",sum(y),"residual of designated subordinate tree per module:",r)
        # Model losing the largest designated residual. Do not invoke that fixture again.
        lost=max(range(len(r)),key=r.__getitem__)
        sign(0,31,1); sign(1,30,1)
        print("After withholding module",lost,"verified late signatures: 2; final residual on survivors: [0, 1, 0]")
        print("All 63 local signatures verified; exact root/leaf indices and 4756-byte signature length matched.")
        print("Independent disposable hierarchies only; no common root, HSM, provisioning timing, or production state test.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("demo",type=Path)
    run(p.parse_args().demo.resolve())
