# SPDX-License-Identifier: MIT
"""Extract factual mask records from a commit-pinned Release-Clocks directory."""
import json,sys,hashlib
from pathlib import Path
PIN={"node.json":"9d86e80811a59704356ffb9b773df4bdeb556a27",
 "python.json":"a96740ccd20d782962d5cd372765ee03f967b2fa",
 "sets.json":"5d9629121d9209d76586397d24ab7d210db3ddfa"}
def load(p,name):
    b=(p/name).read_bytes()
    git=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\x00"+b).hexdigest()
    if git!=PIN[name]:raise ValueError("pinned Git blob mismatch "+name)
    return json.loads(b)
def main():
    p=Path(sys.argv[1]);sets=load(p,"sets.json")
    node=load(p,"node.json")["rows"];python=load(p,"python.json")
    rows=[]
    for d in [*node,*python]:
        h=d["bundle_sha256"];mask=sets["masks"][h]
        assert int(mask,16).bit_count()==d["count"]
        rows.append(dict(source=d.get("project","node"),version=d["tag"],bundle_sha256=h,mask=mask,count=d["count"]))
    print(json.dumps(dict(source_commit="4cbc96a66bce3f8b650118187a9907e937b9461c",git_blobs=PIN,fingerprints=sets["der"],rows=rows),indent=2))
if __name__=="__main__":main()
