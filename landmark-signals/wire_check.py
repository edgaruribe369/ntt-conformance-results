# SPDX-License-Identifier: MIT
"""Cross-check actual RELATIVE-OID contents against OpenSSL full OID DER.

The registered full OID prefix 1.3.6.1.4.1 encodes as 2b06010401;
the remaining contents are exactly the relative ID component encoding.
This is a local ASN.1 experiment, not a TLS network handshake.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from random import Random
from signals import wire_id


def read_der_oid(path):
    der=path.read_bytes()
    assert der[0]==0x06
    if der[1]<128:
        length=der[1];offset=2
    else:
        count=der[1]&127
        length=int.from_bytes(der[2:2+count],'big')
        offset=2+count
    contents=der[offset:]
    assert len(contents)==length and contents.startswith(bytes.fromhex('2b06010401'))
    return contents[5:]


def main():
    rng=Random(1224)
    checks=0
    boundary=(0,1,127,128,129,16383,16384,16385,2097151,2097152,2**31-1,2**32,2**63)
    cases=[(32473,10,g,1,t) for g in (1,127,128,1000) for t in boundary]
    for i in range(204):
        cases.append((32473,10,rng.randint(1,16383),rng.randint(1,256),rng.randrange(2**30)))
    with TemporaryDirectory() as d:
        path=Path(d)/'oid.der'
        for arcs in cases:
            full='1.3.6.1.4.1.'+'.'.join(str(x) for x in arcs)
            subprocess.run(['openssl','asn1parse','-genstr','OID:'+full,'-out',str(path)],
                           check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
            contents=read_der_oid(path)
            encoded=wire_id(arcs)
            assert encoded[0]==len(contents) and encoded[1:]==contents
            checks+=1
    print(subprocess.check_output(['openssl','version'],text=True).strip())
    print('Independent full-OID DER suffix matches',checks)
    print('TLS vector bytes include one ID length octet; full OID tag/length/prefix excluded.')


if __name__=='__main__':
    main()
