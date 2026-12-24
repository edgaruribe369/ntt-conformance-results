# SPDX-License-Identifier: MIT
"""Verify published public-data witnesses with only the standard library."""
import json
from fractions import Fraction as F
from pathlib import Path

def main():
    data=json.loads(Path("data/node-membership.json").read_text())
    r=json.loads(Path("replay.json").read_text())["changing_roster_witness"]
    fingerprints=data["fingerprints"]
    rows=[tuple((int(v["mask"],16)>>j)&1 for j in range(len(fingerprints))) for v in data["rows"]]
    assert all(sum(row)==v["count"] for row,v in zip(rows,data["rows"]))
    cols=[j for j in range(len(fingerprints)) if sum(row[j] for row in rows)<len(rows)]
    reduced=sorted({tuple(row[j] for j in cols) for row in rows})
    signatures=sorted(set(zip(*reduced)))
    A=[list(row) for row in zip(*signatures)]
    assert A==r["incidence"]
    x=list(map(F,r["primal"]));y=list(map(F,r["dual"]))
    assert min(x+y)>=0
    assert all(sum(a*v for a,v in zip(row,x))>=1 for row in A)
    assert all(sum(a*v for a,v in zip(col,y))<=1 for col in zip(*A))
    assert sum(x)==sum(y)==F(3,2)
    J=r["three_actions"];W=r["three_profiles"]
    assert len(set(J))==len(set(W))==3
    assert min(sum(row[j] for j in J) for row in A)>=2
    assert max(sum(A[i][j] for i in W) for j in range(len(x)))<=2
    print("Exact fractional certificate 3/2; three-action and three-profile transcript witness verified.")

if __name__=="__main__":main()
