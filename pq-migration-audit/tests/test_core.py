"""End-to-end checks with synthetic, temporary CSV inputs."""
import json
from itertools import product
from pathlib import Path
import tempfile
import unittest

from pqaudit.core import audit

RH = "request_id\n"
OH = "request_id,hop,group,source\n"


class AuditTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.roster = Path(temp.name) / "roster.csv"
        self.observations = Path(temp.name) / "observations.csv"

    def run_csv(self, ids, records, hops=("edge", "origin"), target="100", **kwargs):
        self.roster.write_text(RH + ids, encoding="utf-8")
        self.observations.write_text(OH + records, encoding="utf-8")
        return audit(self.roster, self.observations, hops, target, **kwargs)

    def test_mixed_missing_and_unknown(self):
        r = self.run_csv("a\nb\nc\nd\n",
                         "a,edge,4588,current\na,origin,4587,current\n"
                         "b,edge,X25519,current\nc,origin,4589,current\n"
                         "d,edge,,current\nd,origin,4588,unknown\n", target="50")
        self.assertEqual((r["requests"],r["required"],r["lower"],r["upper"]), (4,2,1,3))
        self.assertEqual(r["decision"], "UNRESOLVED")
        self.assertEqual(r["hops"]["edge"], dict(hybrid=1,other=1,unknown=2,missing=1))
        self.assertEqual(r["hops"]["origin"], dict(hybrid=2,other=0,unknown=2,missing=1))
        self.assertEqual(r["first_ambiguous_budget"], 0)

    def test_policy_names(self):
        for expected, names in (
            ("hybrid", ("SecP256r1MLKEM768","X25519MLKEM768","SecP384r1MLKEM1024",
                        "4587","4588","4589")),
            ("other", ("secp256r1","secp384r1","secp521r1","X25519","X448",
                       "23","24","25","29","30","NONE")),
            ("unknown", ("","X25519+MLKEM768","0x11EC","4585","4586",
                         "TLS_AES_128_GCM_SHA256","unknown","45880","X25519MLKEM768")),
        ):
            for name in names:
                with self.subTest(name=name):
                    r = self.run_csv("x\n", f"x,edge,{name},current\n",["edge"])
                    self.assertEqual(r["hops"]["edge"][expected], 1)

    def test_trust_is_opt_in(self):
        data = ("a,edge,4588,reported\nb,edge,NONE,reported\nc,edge,4588,unknown\n"
                "d,edge,4588,no-share\ne,edge,,no-share\n")
        for trust, expected in ((False,(0,2,3)), (True,(1,3,1))):
            r = self.run_csv("a\nb\nc\nd\ne\n", data, ["edge"], trust_reported=trust)
            info = r["hops"]["edge"]
            self.assertEqual((info["hybrid"], info["other"], info["unknown"]), expected)
            self.assertIs(r["trust_reported"], trust)

    def test_exact_decimal_threshold(self):
        for text, count in [("0",0), ("0.0000000001",1), ("93.25",373),
                            ("93.25000000000000001",374), ("100.00",400)]:
            r = self.run_csv("".join(f"{i}\n" for i in range(400)), "", target=text)
            self.assertEqual((r["required"],r["target_pct"]), (count,text))
            self.assertEqual(r["decision"], "MEETS" if count == 0 else "UNRESOLVED")

    def test_movement(self):
        ids = "".join(f"r{i}\n" for i in range(1000))
        data = "".join(f"r{i},{hop},{4588 if i < 950 else 29},current\n"
                       for i in range(1000) for hop in ("edge", "origin"))
        for k,low,verdict in [(41,930,"MEETS"),(42,929,"UNRESOLVED")]:
            r = self.run_csv(ids,data,target="93",max_moved=k)
            self.assertEqual((r["lower"],r["upper"],r["decision"]), (low,950,verdict))
            self.assertEqual(r["first_ambiguous_budget"],42)

    def test_full_cartesian_groups(self):
        for size in (1,2,3):
            hops = [f"edge{i}" for i in range(size)]
            records = []
            ids = []
            for i,vector in enumerate(product(("4588","29","unknown","absent"),repeat=size)):
                ids.append(f"id{i}\n")
                for label, hop in zip(vector,hops):
                    if label != "absent":
                        records.append(f"id{i},{hop},{label},current\n")
            r = self.run_csv("".join(ids),"".join(reversed(records)),hops)
            self.assertEqual((r["lower"],r["upper"],r["decision"]), (1,3**size,"BELOW"))

    def test_private_values_omitted(self):
        key = "keep-this-private"
        r = self.run_csv(key+"\n", f"{key},edge,{key},unknown\n")
        self.assertNotIn(key, json.dumps(r))
        for bad in [f"{key},edge,4588,{key}", f"other,{key},4588,current",
                    f"{key},edge,4588,current\n{key},edge,4587,current"]:
            with self.assertRaises(ValueError) as err:
                self.run_csv(key+"\n", bad+"\n")
            self.assertNotIn(key, str(err.exception))

    def test_input_validation(self):
        for ids,data in [("", ""), ("a\na\n",""), ("a\n\n",""), ("b\n","a,edge,29,current\n"),
                         ("a\n","a,wrong,29,current\n"), ("a\n","a,edge,29\n"),
                         ("a\n","a,edge,29,current,extra\n"), ("a\n","a,edge,29,\n"),
                         ("a\n","a,edge,29,Current\n"), ("a\n","a,edge,29, current\n"),
                         ("a\n",'a,edge,"unterminated,current\n'),
                         ("a\n","a,edge,,unknown\na,edge,29,current\n")]:
            with self.assertRaises(ValueError):
                self.run_csv(ids,data)
        for opts in ({"hops":[]},{"hops":"edge"},{"hops":["edge","edge"]},{"hops":["@"]},
                     {"max_moved":-1},{"max_moved":2},{"max_moved":True},
                     {"hops":["a","b","c"],"max_moved":1},{"trust_reported":"false"}):
            with self.assertRaises(ValueError):
                self.run_csv("a\n","",**opts)
        for target in (None,1,True,1.0,"100.001","-0.1","NaN","1e2","93%","0.",""):
            with self.assertRaises(ValueError):
                self.run_csv("a\n","",target=target)

    def test_headers_encoding_and_missing_files(self):
        for roster, observations in [(b"request\na\n",OH.encode()),
                                     (b"request_id\n\xff\n",OH.encode()),
                                     (b"request_id\na\n",b"request_id,hop,source,group\n")]:
            self.roster.write_bytes(roster)
            self.observations.write_bytes(observations)
            with self.assertRaises(ValueError):
                audit(self.roster,self.observations,["edge"],"90")
        self.roster.unlink()
        with self.assertRaises(ValueError):
            audit(self.roster,self.observations,["edge"],"90")


if __name__ == "__main__":
    unittest.main()
