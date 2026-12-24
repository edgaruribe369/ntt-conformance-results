# SPDX-License-Identifier: MIT
"""Synthetic CMS objects only. Do not use real credentials."""
from controls import tlv
from tempfile import TemporaryDirectory
from pathlib import Path
from contextlib import redirect_stdout
import sys
from validate import validate
from os import urandom
from cryptography.hazmat.primitives.asymmetric.mlkem import MLKEM768PrivateKey,MLKEM1024PrivateKey
from cryptography.hazmat.primitives.keywrap import aes_key_wrap
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.serialization import Encoding,PrivateFormat,NoEncryption

def make(folder, length):
    key,iv=urandom(32),urandom(12)
    plain=urandom(length)
    (folder/'plain.bin').write_bytes(plain)
    enc=AESGCM(key).encrypt(iv,plain,None)
    ris=[]
    x=bytes.fromhex
    z=x('020100')
    for t in [MLKEM768PrivateKey]*4+[MLKEM1024PrivateKey]*4:
        pri=t.generate()
        sid=urandom(20)
        (folder/(sid.hex()+'.pem')).write_bytes(pri.private_bytes(Encoding.PEM,PrivateFormat.PKCS8,NoEncryption()))
        s,c=pri.public_key().encapsulate()
        oid=x('300b06096086480165030404')+bytes([2 if len(c)==1088 else 3])
        wrap=x('300b060960864801650304012d')
        klen=x('020120')
        info=tlv(48,wrap,klen)
        kek=HKDF(hashes.SHA256(),32,None,info).derive(s)
        wrapped=aes_key_wrap(kek,key)
        ri=tlv(48,z,tlv(128,sid),oid,tlv(4,c),x('300d060b2a864886f70d010910031c'),klen,wrap,tlv(4,wrapped))
        ris.append(tlv(164,x('060b2a864886f70d0109100d03'),ri))
    a=tlv(48,x('060960864801650304012e'),tlv(48,tlv(4,iv),x('020110')))
    eci=tlv(48,x('06092a864886f70d010701'),a,tlv(128,enc[:-16]))
    for u in range(5):
        for v in range(5):
            if not u+v:
                continue
            group=sorted(ris[:u]+ris[4:4+v])
            e=tlv(48,z,tlv(49,*group),eci,tlv(4,enc[-16:]))
            ci=tlv(48,x('060b2a864886f70d0109100117'),tlv(160,e))
            (folder/f'{u}_{v}.der').write_bytes(ci)
            h=sum(map(len,group))
            print(length,u,v,h,len(ci)-h,len(ci),sep=',')

if __name__=='__main__':
    print('payload,n768,n1024,records,common,total')
    for length in [32,128,512,1024,2048,4096,16384,60000,63000,65536]:
        with TemporaryDirectory(dir='.') as tmp:
            make(Path(tmp),length)
            with redirect_stdout(sys.stderr):
                validate(Path(tmp))
