"""Verify layout.csv with direct packet fills and a reachable-byte oracle.

Run python3 -B validation/check_layout.py from the study root.
"""
# SPDX-License-Identifier: MIT
from collections import defaultdict
from itertools import product
from validate_paths import rows, flights, first, initial


def serve(m, sh, hs, h, join):
    if not join:
        total = first(initial(m, sh, 5))
    else:
        # First Initial includes the ACK. Fill each packet before opening
        # another. Append one Handshake packet to the last when possible.
        total = 0
        ack = 5
        while sh:
            size = 49 + ack
            ack = 0
            data = min(sh, m-size)
            sh -= data
            size += data
            if sh == 0 and hs and size+h < m:
                data = min(hs, m-size-h)
                size += data+h
                hs -= data
            total += max(1200,size)
    while hs:
        data = min(hs,m-h)
        hs -= data
        total += data+h
    return total


def cases():
    history = [row for row in flights() if row[0][0] != "local"]
    if len(history)!=72:
        raise ValueError("wrong history count")
    for m in range(1200,1473):
        for h,join in product((48,50),(0,1)):
            by_family=defaultdict(list)
            for (label,alg,inter),ch,sh,hs in history:
                sent = serve(m,sh,hs,h,join)
                client = initial(m,ch,0)
                threshold,rem=divmod(sent,3)
                threshold+=bool(rem)
                permitted = (client >> threshold) << threshold
                need = first(permitted) if sent<=10*m else None
                by_family[alg,inter].append((hs,sent,need,label))
            for (alg,inter),group in by_family.items():
                if len(group)!=12:
                    raise ValueError("missing cases")
                yield (h,join,m,alg,inter),group


def main():
    reference = {}
    peaks = {}
    for key,group in cases():
        if any(need is None for _,_,need,_ in group):
            continue
        result = tuple(max(col)-min(col) for col in list(zip(*group))[:3])
        reference[key]=result
        if key[:2] not in peaks or peaks[key[:2]][0] < result[2]:
            peaks[key[:2]]=(result[2],key[2:])
    n=len(reference)
    for r in rows("layout.csv"):
        key=(int(r["hs_overhead"]),int(r["coalesce"]),int(r["M"]),
             r["algorithm"],int(r["intermediate"]))
        vals=tuple(int(r[x+"_span"]) for x in ("crypto","server","need"))
        check=reference.pop(key,None)
        if check != vals:
            raise ValueError((key,check,vals))
    if reference:
        raise ValueError(("missing",next(iter(reference))))
    print(n, "layout rows matched. Peaks",peaks)


if __name__=="__main__":
    main()
