"""Compare the exact shared-uplink replay to a separate event implementation."""
# SPDX-License-Identifier: MIT
from pathlib import Path
from random import Random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from priority import complete
from shared import simulate


def main():
    rng = Random(51802)
    for _ in range(1400):
        n = rng.randint(1,8)
        r = sorted(rng.randint(0,45_000) for _ in range(n))
        c,s,f = ([rng.randint(1,1800) for _ in r],
                 [rng.randint(1,15_642) for _ in r],
                 [rng.randint(1,100) for _ in r])
        u,d = rng.randint(600,9000),rng.randint(600,20000)
        p = rng.randint(0,500)
        expected = complete([x*u*d for x in r],[8000*x*d for x in c],
                            [8000*x*u for x in s],[8000*x*d for x in f],p*u*d)
        got = simulate(r,c,s,f,u,d,outgoing_us=p,incoming_us=p)
        assert list(got.completed)==expected
    print("1400 shared-uplink traces agreed between independent event implementations")


if __name__=="__main__":
    main()
