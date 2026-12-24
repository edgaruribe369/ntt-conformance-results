# SPDX-License-Identifier: MIT
"""Local HSS reference check, using disposable synthetic keys/messages."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def run(demo):
    # HSS 5/5 with SHA256 N32 LMOTS w=4, p=67.
    lms_sig = 4 + 4 + 32 * 68 + 4 + 32 * 5
    lms_pub = 56
    with TemporaryDirectory() as t:
        folder=Path(t)
        def invoke(*args):
            return subprocess.run([str(demo),*args], cwd=folder,
                                  check=True, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT).stdout
        invoke("genkey","fixture","5/4,5/4:2000")
        batches=[5,9,18,5,27]
        consumed=0
        for size in batches:
            names=[]
            for i in range(consumed,consumed+size):
                name=f"fixture-{i:03}.bin"
                (folder/name).write_bytes(b"local synthetic reserve check "+str(i).encode())
                names.append(name)
            invoke("sign","fixture",*names)
            out=invoke("verify","fixture",*names).decode(errors="replace")
            for i,name in enumerate(names,consumed):
                assert f"Verifying {name}\n    Signature verified" in out
                body=(folder/(name+".sig")).read_bytes()
                assert len(body)==4+2*lms_sig+lms_pub
                assert int.from_bytes(body[:4],"big")==1
                root=int.from_bytes(body[4:8],"big")
                leaf=int.from_bytes(body[4+lms_sig+lms_pub:8+lms_sig+lms_pub],"big")
                assert (root,leaf)==divmod(i,32)
            assert "Signature NOT verified" not in out
            consumed+=size
            root,leaf=divmod(consumed-1,32)
            # Because this controlled fixture signed sequentially without other
            # participants, the last consumed position determines the residual.
            print("checkpoint signed",consumed,"root_index",root,
                  "last_leaf",leaf,"current_tree_residual",31-leaf)
        print("verified",consumed,"synthetic signatures in",len(batches),
              "separate sign/verify invocations; raw signature bytes",len(body))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("demo",type=Path)
    args=p.parse_args()
    run(args.demo.resolve())
