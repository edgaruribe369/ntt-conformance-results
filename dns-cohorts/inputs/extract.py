"""Offline verifier for the fixed archive in archive.csv, not a general DNS parser."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from base64 import b64decode
from csv import DictReader,writer
from datetime import datetime,timezone
from hashlib import sha256
from pathlib import Path
from struct import pack
import sys
from cryptography.hazmat.primitives.asymmetric import padding,rsa
from cryptography.hazmat.primitives import hashes

T={'NS':2,'SOA':6,'RRSIG':46,'NSEC':47,'DNSKEY':48}
ANCHOR='e06d44b80b8f1d39a95c0b0d7c65d08458e880409bbc683457104237c7f8ec8d'

def utc(s):
    return int(datetime.strptime(s,'%Y%m%d%H%M%S').replace(tzinfo=timezone.utc).timestamp())

def name(s):
    assert s.endswith('.')
    return b''.join(bytes([len(x)])+x.lower().encode('ascii') for x in s.split('.'))

def encode(fields):
    typ=fields[3]
    v=fields[4:]
    if typ=='NS':
        return name(v[0])
    if typ=='SOA':
        return name(v[0])+name(v[1])+pack('!5I',*map(int,v[2:]))
    if typ=='DNSKEY':
        return pack('!HBB',*map(int,v[:3]))+b64decode(''.join(v[3:]),validate=True)
    assert typ=='NSEC' and set(v[1:])==T.keys()
    bits=bytearray(7)
    for s in v[1:]:
        bits[T[s]//8]|=128>>(T[s]%8)
    return name(v[0])+bytes([0,len(bits)])+bits

def keytag(b):
    a=sum(x<<(8 if i%2==0 else 0) for i,x in enumerate(b))
    return (a+(a>>16)) & 65535

def rows(m,folder):
    data=(folder/m['commit']).read_bytes()
    apex=b''.join(line+b'\n' for line in data.splitlines() if line.startswith(b'.\t'))
    assert sha256(apex).hexdigest()==m['apex_sha256']
    rr=[s.split() for s in apex.decode('ascii').splitlines()]
    assert len(rr)==21 and all(f[0]=='.' and f[2]=='IN' for f in rr)
    now=int(datetime.strptime(m['commit_utc'],'%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=timezone.utc).timestamp())
    serial=next(int(x[6]) for x in rr if x[3]=='SOA')
    ks={}
    for f in rr:
        if f[3]=='DNSKEY':
            raw=encode(f)
            assert raw[2:5]==bytes([3,8,3])
            tag=keytag(raw)
            assert tag not in ks
            if tag==20326:
                assert sha256(b'\0'+raw).hexdigest()==ANCHOR
            ks[tag]=rsa.RSAPublicNumbers(int.from_bytes(raw[5:8],'big'),int.from_bytes(raw[8:],'big')).public_key()
    assert set(ks)=={20326,42351}
    sigs=[x for x in rr if x[3]=='RRSIG']
    assert len(sigs)==4 and {x[4] for x in sigs}=={'DNSKEY','SOA','NS','NSEC'}
    for f in sorted(sigs,key=lambda x:x[4]):
        typ=f[4]
        ttl=int(f[7])
        exp,inc=utc(f[8]),utc(f[9])
        tag=int(f[10])
        assert inc<=now<exp and f[5:7]==['8','0'] and f[11]=='.'
        assert tag==(20326 if typ=='DNSKEY' else 42351)
        group=[x for x in rr if x[3]==typ]
        assert group and all(int(x[1])==ttl for x in group+[f])
        signed=pack('!HBBIIIH',T[typ],8,0,ttl,exp,inc,tag)+b'\0'
        for rdata in sorted(map(encode,group)):
            signed+=b'\0'+pack('!HHIH',T[typ],1,ttl,len(rdata))+rdata
        sig=b64decode(''.join(f[12:]),validate=True)
        ks[tag].verify(sig,signed,padding.PKCS1v15(),hashes.SHA256())
        yield m['commit_utc'],serial,typ,ttl,inc,exp,exp-inc,exp-now,tag,len(sig),min(ttl,exp-now)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    with Path(__file__).with_name('archive.csv').open() as handle:
        entries=list(DictReader(handle))
    assert len(entries)==28 and len({m['commit'] for m in entries})==28
    output=[row for m in entries for row in rows(m,Path(sys.argv[1]))]
    w=writer(sys.stdout,lineterminator='\n')
    w.writerow('commit_utc serial type ttl inception_unix expiration_unix lifetime remaining key_tag signature_bytes cap_at_commit'.split())
    w.writerows(output)
