# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent contract verifier and compact matrix export for the in-memory fixture."""
import csv
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ALLOWED = {"L": frozenset("c"), "T": frozenset("cp"), "P": frozenset("p"), "W": frozenset("cp")}

def verify(path):
    rows = list(csv.DictReader(Path(path).open()))
    assert rows, "empty fixture"
    stages = "LTPW" if any("W" in tuple(row[n] for n in ("client_kex","client_auth","server_kex","server_auth")) for row in rows) else "LTP"
    profiles = tuple(itertools.product(stages, repeat=2))
    trials = sorted({int(row["trial"]) for row in rows})
    assert trials == list(range(len(trials)))
    by_cell = defaultdict(list)
    outcomes = Counter()
    for r in rows:
        ck, ca, sk, sa = (r[n] for n in ("client_kex", "client_auth", "server_kex", "server_auth"))
        kex, auth = ALLOWED[ck] & ALLOWED[sk], ALLOWED[ca] & ALLOWED[sa]
        expected = bool(kex and auth)
        ok = r["available"] == "1"
        assert ok == expected, (r, "unexpected availability")
        fields = tuple(int(r[x]) for x in ("tls_handshake", "certificate_verified", "app_record", "resumed"))
        if ok:
            assert fields == (1,1,1,0), (r,"incomplete validated exchange")
            assert r["verified_chain_length"] == "2"
            # This assertion is an empirical contract for the configured
            # build, not a claim of mandatory TLS preference semantics.
            expect_pq_kex = "p" in kex and not (ck == "W" and "c" in kex)
            expect_pq_auth = "p" in auth and not (ca == "W" and "c" in auth)
            assert r["selected_group"] == ("X25519MLKEM768" if expect_pq_kex else "x25519"), r
            assert r["tls_signature"] == ("mldsa65" if expect_pq_auth else "ecdsa_secp256r1_sha256"), r
            if expect_pq_auth:
                assert {r["leaf_key"],r["root_key"]} == {"ML-DSA-65"}, r
                assert {r["leaf_signature"],r["root_signature"]} == {"id-ml-dsa-65"}, r
            else:
                assert {r["leaf_key"],r["root_key"]} == {"EC"}, r
                assert {r["leaf_signature"],r["root_signature"]} == {"ecdsa-with-SHA256"}, r
            assert (r["hybrid_kex"] == "1") == expect_pq_kex, r
            assert (r["pq_auth"] == "1") == expect_pq_auth, r
        else:
            assert fields == (0,0,0,-1), r
            assert r["verified_chain_length"] == "0"
            assert r["hybrid_kex"] == r["pq_auth"] == "0"
        verdict = (int(r["available"]),int(r["hybrid_kex"]),int(r["pq_auth"]))
        outcomes[verdict] += 1
        by_cell[(ck,ca,sk,sa)].append((int(r["trial"]),verdict))
    assert set(by_cell) == set(itertools.product(stages,repeat=4))
    cells = {}
    for cell, vals in by_cell.items():
        assert len(vals) == len(trials), (cell,vals)
        assert sorted(t for t,v in vals) == trials
        assert len({v for t,v in vals}) == 1, (cell,vals)
        v = vals[0][1]
        cells[cell] = {"available":v[0],"hybrid_kex":v[1],"pq_auth":v[2],"joint":v[1]*v[2]}
    labels = ["".join(p) for p in profiles]
    matrix = {field:[[cells[cp+sp][field] for sp in profiles] for cp in profiles]
              for field in ["available","hybrid_kex","pq_auth","joint"]}
    sync = {field:[[cells[(c,c,s,s)][field] for s in stages] for c in stages]
            for field in matrix}
    out = {
        "trials":len(trials),"observations":len(rows),"distinct_config_cells":len(cells),
        "profile_axis":"key-exchange stage followed by authentication stage",
        "profiles": labels,"matrix_9x9" if len(stages)==3 else "matrix_16x16": matrix,"synchronized_stages":list(stages),
        "matrix_synchronized_3x3" if len(stages)==3 else "matrix_synchronized_4x4":sync,
        "result_counts": {
           "unavailable":sum(v for (a,k,p),v in outcomes.items() if not a),
           "available_classical_both":outcomes[(1,0,0)],
           "available_hybrid_classical_auth":outcomes[(1,1,0)],
           "available_classical_kex_pq_auth":outcomes[(1,0,1)],
           "available_hybrid_and_pq_auth":outcomes[(1,1,1)]
         },
        "control_scope":"local synthetic TLS 1.3, verified hostname and synthetic trust chain, non-resumed; no transport or workload deployment claims"
    }
    return out
if __name__ == "__main__":
    print(json.dumps(verify(sys.argv[1] if len(sys.argv)>1 else "observations.csv"),indent=2))
