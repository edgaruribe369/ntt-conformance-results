"""Independent one-file inverse via cumulative capacity since the last reset."""
# SPDX-License-Identifier: MIT
from itertools import product
from resume import Chain, Window


def threshold(size, calendar):
    since_reset = 0
    best = None
    for w in calendar:
        if w.reset:
            since_reset = 0
        payload = w.payload if w.file_cap>=size and w.rotations else 0
        since_reset += payload
        if since_reset >= size:
            k = max(0,size-payload)
            best = k if best is None else min(best,k)
    return best


def main():
    checked = 0
    for size in range(1,8):
        chain = Chain([size])
        modes = [Window(b,1,size,reset=reset) for b,reset in product(range(8),(False,True))]
        modes += [Window(8,1,size-1),Window(8,0,size)]
        for dates in product(modes,repeat=3):
            expected = threshold(size,dates)
            observed = chain.minimum_cache([(w,) for w in dates],0)
            assert expected==observed,(size,dates,expected,observed)
            checked += 1
    print(checked,"single-file closed form checks")


if __name__ == "__main__":
    main()
