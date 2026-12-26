"""Offline synthetic A RRset. Retain lengths only."""
# SPDX-License-Identifier: MIT
from cryptography.hazmat.primitives.asymmetric import mldsa,rsa,padding
from cryptography.hazmat.primitives import hashes
from struct import pack
from csv import writer
import sys

def sample(alg):
    sk=(rsa.generate_private_key(public_exponent=65537,key_size=2048)
        if alg==8 else mldsa.MLDSA44PrivateKey.generate())
    pk=sk.public_key()
    if alg==8:
        p=pk.public_numbers()
        assert p.e==65537
        raw=b'\x03\x01\x00\x01'+p.n.to_bytes(256,'big')
    else:
        raw=pk.public_bytes_raw()
    dns=pack('!HBB',256,3,alg)+raw
    s=sum(b<<(8 if i%2==0 else 0) for i,b in enumerate(dns))
    tag=(s+(s>>16))&65535
    name=b'\x07example\x07invalid\x00'
    ttl=3600
    start=1798243200
    header=pack('!HBBIIIH',1,alg,2,ttl,start+7020,start,tag)+name
    rr=name+pack('!HHIH4B',1,1,ttl,4,192,0,2,1)
    message=header+rr
    extras=(padding.PKCS1v15(),hashes.SHA256()) if alg==8 else ()
    sig=sk.sign(message,*extras)
    pk.verify(sig,message,*extras)
    record=name+pack('!HHIH',46,1,ttl,len(header)+len(sig))+header+sig
    return alg,len(dns),len(message),len(sig),len(record),len(record+rr)

if __name__=='__main__':
    w=writer(sys.stdout,lineterminator='\n')
    w.writerow('algorithm dnskey_rdata signed_input signature rrsig pair'.split())
    for a in (8,18):
        results={sample(a) for _ in range(5)}
        assert len(results)==1
        w.writerow(results.pop())
