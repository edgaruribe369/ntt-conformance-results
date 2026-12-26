"""Measured byte sizes, modeled link rates and releases. No network activity."""
# SPDX-License-Identifier: MIT
from fractions import Fraction
from priority import complete

TICKS_PER_BYTE_KBPS = 8_000
RELEASES_US = [0,5,10]
HELLO = [1658]*3
CLIENT_FINISHED = [80]*3
DECLINED = [1329,10156,1329]
ACCEPTED = [1329]*3


def compute(up,down,one_way,server_flight):
    # Multiply microseconds by up*down for exact arithmetic.
    A = TICKS_PER_BYTE_KBPS*down
    B = TICKS_PER_BYTE_KBPS*up
    scale = up*down
    ends = complete([scale*t for t in RELEASES_US],[A*x for x in HELLO],
                    [B*x for x in server_flight],[A*x for x in CLIENT_FINISHED],
                    scale*one_way)
    receipt = tuple(Fraction(x,scale) for x in ends)
    worst = max(x-y for x,y in zip(receipt, RELEASES_US, strict=True))
    return receipt,worst


def main():
    before = compute(1000,120000,100,DECLINED)
    fast = compute(1000,200000,100,DECLINED)
    accepted = compute(1000,120000,100,ACCEPTED)
    assert before[0] == (Fraction(27268),Fraction(41172),Fraction(41812))
    assert fast[0] == (Fraction(27268),Fraction(27908),Fraction(1051629,25))
    assert accepted[0] == (Fraction(27268),Fraction(27908),Fraction(210503,5))
    assert before[1] == Fraction(41802)
    assert fast[1]-before[1] == Fraction(6329,25)
    assert accepted[1]-before[1] == Fraction(1443,5)
    print("120 Mbps down, middle declined:", *(float(x) for x in before[0]), "worst", float(before[1]))
    print("200 Mbps down, middle declined:", *(float(x) for x in fast[0]), "worst", float(fast[1]))
    print("120 Mbps down, all accepted:", *(float(x) for x in accepted[0]), "worst", float(accepted[1]))


if __name__ == "__main__":
    main()
