#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Two channels matched in second and fourth moments."""
import numpy as np
from finite import evaluate, scaled, Q


def main():
    c = Q(1)/5
    print("n,c,qA,DA,scaledA,qB,DB,scaledB,DA-DB,scaled_gap")
    for n in [319,320,321,1279,1280,1281]:
        za, da, _ = evaluate(n,c,3)
        zb, db, _ = evaluate(n,c,np.sqrt(Q(13)/3),w=Q(4)/5)
        va, vb = scaled(n,c,da), scaled(n,c,db)
        print(f"{n},0.2,{za:.14f},{da:.14f},{va:.10f},{zb:.14f},{db:.14f},{vb:.10f},{da-db:.14f},{va-vb:.10f}")


if __name__ == "__main__":
    main()
