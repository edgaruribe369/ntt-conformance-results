# SPDX-License-Identifier: MIT
"""Independent DER length and release-event audit for measure.c. Python 3.10+."""
from csv import DictReader
from pathlib import Path
import sys

def tlv(n):
    return 2+n+(0 if n<=127 else (n.bit_length()+7)//8)

def integer(n):
    return tlv((n.bit_length()+8)//8)

def measure(tag,number,base,count,sig):
    # AlgorithmIdentifier, absent parameters. OID contents are 3 or 9 bytes.
    alg=tlv(tlv(3 if tag=='Ed25519' else 9))
    issuer=tlv(tlv(tlv(5+tlv(len('Offline CRL Lab')))))
    aki=tlv(5+tlv(tlv(tlv(20))))
    crl_number=tlv(5+tlv(integer(number)))
    indicator=tlv(5+3+tlv(integer(base))) if base else 0
    extensions=tlv(tlv(aki+crl_number+indicator))
    reason=tlv(tlv(5+tlv(tlv(1))))
    entry=tlv(tlv(16)+tlv(13)+reason)
    assert entry==49
    changes=tlv(count*entry) if count else 0
    tbs=tlv(integer(1)+alg+issuer+2*tlv(13)+changes+extensions)
    return tlv(tbs+alg+tlv(1+sig))

def check(path, schedule=None):
    changes={i:(512 if i==120 else 1) for i in range(120,257)}
    if schedule:
        with Path(schedule).open(newline='') as source:
            changes={int(r['number']):int(r['new_revocations']) for r in DictReader(source)}
        assert list(changes)==list(range(120,257))
    # Independent event replay from complete snapshots.
    timeline={}
    count=0
    for i,n in changes.items():
        count+=n
        timeline[i]=set(range(count))
        if 150<=i<170: timeline[i].add(-1)
        if 220<=i<240: timeline[i].add(-2)
    # Union all changed serials since each base, including transient holds.
    history={}
    changed=set()
    for j in range(256,120,-1):
        changed.update(timeline[j-1]^timeline[j])
        history[j-1]=(len(changed),len(changed-timeline[256]))
    with Path(path).open(newline='') as source:
        rows=list(DictReader(source))
    by_key={(r['algorithm'],int(r['number']),int(r['base'])):r for r in rows}
    assert len(by_key)==len(rows)==1092
    for tag,sig in [('Ed25519',64),('ML-DSA-44',2420),('ML-DSA-65',3309),('ML-DSA-87',4627)]:
        for i in range(120,257):
            for n,b in [(i,0)]+([(256,i)] if i<256 else []):
                row=by_key[tag,n,b]
                if b:
                    expected,removed=history[b]
                else:
                    removed=0
                    expected=len(timeline[n])
                assert row['kind']==('delta' if b else 'full')
                assert (int(row['entries']),int(row['removals']))==(expected,removed)
                assert int(row['signature_bytes'])==sig
                assert int(row['der_bytes'])==measure(tag,n,b,expected,sig),row
    print('1092 DER lengths and status histories matched')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    check(*sys.argv[1:])
