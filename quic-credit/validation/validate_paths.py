"""Independent enumeration of reachable UDP byte totals for the archived QUIC grid.

Run from the project directory with Python 3.10+. Only reads local measurements.
The bitset enumerates totals, not packet contents or timings.
"""
# SPDX-License-Identifier: MIT
from csv import DictReader
from functools import lru_cache
from itertools import product
from pathlib import Path


def rows(path):
    with open(path, newline="") as f:
        return list(DictReader(f))


def framed(data):
    # Size-only TLV stand-in. Its tag is immaterial to length.
    n = len(data)
    if n < 128:
        return b"\x04" + bytes([n]) + data
    encoded = []
    while n:
        n, low = divmod(n, 256)
        encoded.insert(0, low)
    return bytes([4, 128 + len(encoded), *encoded]) + data


def certificate(rest, spki, cv):
    algorithm = bytes(13)
    signed = framed(bytes(rest) + algorithm + bytes(spki))
    bits = framed(b"\x00" + bytes(cv-8))
    return len(framed(signed + algorithm + bits))


def flights():
    source = Path("inputs/flights.csv")
    if not source.is_file():
        source = Path("flights.csv")
    recorded = rows(source)
    metadata = rows("inputs/metadata.csv")
    if len(metadata) != 12 or len(recorded) != 6:
        raise ValueError("unexpected fixture counts")
    expected = set(product(("ML-DSA-44","ML-DSA-65","ML-DSA-87"), (0,1)))
    for raw in recorded:
        alg = raw["algorithm"]
        f = {k:int(v) for k,v in raw.items() if k!="algorithm"}
        count = f["intermediate"]
        expected.remove((alg,count))
        if f["Certificate"] != 8+5*(1+count)+f["leaf"]+f["issuer"]:
            raise ValueError("local certificate framing mismatch")
        def scenario(label, total):
            return ((label,alg,count),f["CH"],f["SH"],f["EE"]+total+f["CV"]+f["Finished"])
        yield scenario("local",f["Certificate"])
        for row in metadata:
            total = 8
            for field in ("leaf_rest","issuer_rest")[:1+count]:
                total += 5+certificate(int(row[field]), f["spki"], f["CV"])
            yield scenario(row["label"], total)


@lru_cache(maxsize=1)
def totals(limit):
    # Bit b of current means b total wire bytes are reachable by concatenating
    # this many datagrams, each of any integral length from 1200 through M.
    current = 1
    results = []
    for _ in range(10):
        nxt = 0
        for size in range(1200, limit+1):
            nxt |= current << size
        results.append(nxt)
        current = nxt
    return results


@lru_cache(maxsize=1024)
def initial(limit, message, ack):
    reachable = 0
    for number, bits in enumerate(totals(limit), start=1):
        if number > message:
            break
        # One positive fragment per datagram is always possible if the sum
        # capacity suffices, since every individual capacity exceeds one even
        # after reserving ACK space on the first. Any slack becomes padding.
        minimum = number*49 + message + ack
        reachable |= (bits >> minimum) << minimum
    return reachable


def first(bits, cost=0):
    # Visit successive reachable totals until amplification credit suffices.
    while bits:
        low = bits & -bits
        total = low.bit_length()-1
        if 3*total >= cost:
            return total
        bits -= low
    return None


def compute():
    scenarios = list(flights())
    for limit in range(1200,1473):
        for (label,alg,count),ch,sh,stream in scenarios:
            client = initial(limit,ch,0)
            base = first(client)
            server = first(initial(limit,sh,5))
            # Handshake packets have no floor. Greedily taking full fragments
            # minimizes the number of per-packet charges.
            while stream:
                chunk = min(stream,limit-50)
                server += chunk+50
                stream -= chunk
            need = first(client,server) if server <= 10*limit else None
            yield (limit,label,alg,count), (base,server,need)


def main():
    expected = dict(compute())
    if len(expected) != 78*273:
        raise ValueError("incomplete reference grid")
    for r in rows("paths.csv"):
        key = int(r["M"]),r["label"],r["algorithm"],int(r["intermediate"])
        value = int(r["base"]),int(r["server"]),int(r["need"]) if r["need"] else None
        oracle = expected.pop(key,None)
        if value != oracle:
            raise ValueError((key, value, oracle))
    if expected:
        raise ValueError(("missing",next(iter(expected))))
    print("21,294 paths matched exhaustive UDP-byte reachability")


if __name__ == "__main__":
    main()
