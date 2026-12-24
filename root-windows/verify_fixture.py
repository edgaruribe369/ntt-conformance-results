"""Repeat the signed size measurements using the original fixture."""
# SPDX-License-Identifier: MIT
from itertools import combinations
from fixture import Lab
from study import DATA


def main():
    fixture = Lab(5, 3, 65)
    edges = {(i,j): n for i,j,n in DATA["mldsa65_edges"]}
    for i,j in combinations(range(6),2):
        assert fixture.emit(i,j,101,False,False)[2] == edges[(i,j)]
    count = 0
    for n in range(5):
        for stops in combinations(range(1,5),n):
            chain = (0,*stops,5)
            for version,(i,j) in enumerate(zip(chain,chain[1:]),101):
                assert fixture.emit(i,j,version,False,False)[2] == edges[(i,j)]
                count += 1
    print(f"15 edge sizes and {count} signed transitions across the 16 chains match.")


if __name__ == "__main__":
    main()
