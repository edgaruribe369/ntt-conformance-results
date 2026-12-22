# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from segments import compare, score

HERE = Path(__file__).resolve().parent


def make(example, n, changed=0, roster=False):
    for i in range(n):
        out = dict(example_id=example, position=i, evaluation_id="eval", tokenizer_id="tok")
        if not roster:
            out["top1_token_id"] = int(i < changed)
        yield json.dumps(out).encode()+b"\n"


class Cases(unittest.TestCase):
    def test_exact_integer_boundary(self):
        self.assertEqual(score([(1,100)]*50,5000)["every_example"],"MEETS")
        a = score([(2,192)]+[(0,192)]*95,18432)
        self.assertEqual((a["overall"],a["every_example"],a["examples_below"]),("MEETS","BELOW",1))
        self.assertEqual(score([(1,192)],192)["every_example"],"INSUFFICIENT")

    def test_omit_or_swap(self):
        x = list(make("a",3))
        for r in (make("b",3,roster=True), make("a",2,roster=True), make("a",4,roster=True)):
            with self.assertRaises(ValueError):
                compare(x,x,r,"eval","tok",3)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as d:
            a,b,r=[Path(d)/s for s in ("a","b","r")]
            for dest,flips,roster in ((a,0,False),(b,2,False),(r,0,True)):
                dest.write_bytes(b"".join(make("hidden-a",192,flips,roster))+
                                 b"".join(make("hidden-b",4000,0,roster)))
            for policy, code in (("overall",0),("every-example",1)):
                p=subprocess.run([sys.executable,"-B",str(HERE/"segments.py"),"--reference",a,
                                  "--candidate",b,"--roster",r,"--expected-rows","4192",
                                  "--evaluation-id","eval","--tokenizer-id","tok","--policy",policy],
                                 capture_output=True,text=True)
                self.assertEqual(p.returncode,code,p.stderr)
                self.assertNotIn("hidden",p.stdout)
                self.assertEqual(json.loads(p.stdout)["examples_below"],1)

    def test_archive(self):
        x=json.loads((HERE/"adapter-summary.json").read_text())["methods"]
        for k,expected in (("bf16 nearest",(724,153,1)),("bf16 loud",(392,59,2)),("fp16 nearest",(58,1,12))):
            a=x[k]
            self.assertEqual((a["disagreements"],a["examples_below"],a["every_example_passes"]),expected)
            self.assertEqual((a["trials"],a["examples"],a["overall_passes"]),(239616,1248,13))

    def test_counts(self):
        for invalid in ([(1,0)],[(2,1)],[(-1,1)],[(True,1)],[(0,2)],[]):
            with self.assertRaises(ValueError):
                score(invalid,1)


if __name__=="__main__":
    unittest.main()
