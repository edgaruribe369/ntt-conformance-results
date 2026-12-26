"""Offline valid-input encoder for one fixed CMS measurement profile. Not a mail client."""
# SPDX-License-Identifier: MIT
from datetime import datetime,timezone,timedelta
from os import urandom
from cryptography import x509
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import mlkem,ed25519
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
from cryptography.hazmat.primitives.keywrap import aes_key_wrap
from cryptography.hazmat.primitives.serialization import Encoding


def field(tag,*args):
    data=b''.join(args)
    size=len(data)
    count=(size.bit_length()+7)//8
    length=bytes([size]) if size<128 else bytes([128+count])+size.to_bytes(count,'big')
    return bytes([tag])+length+data

def seq(*fields):
    return field(48,*fields)

def oid(hexcode):
    return field(6,bytes.fromhex(hexcode))

def keys(n,level):
    """Independent short-lived fixture certificates. No external trust anchors."""
    pair={768:mlkem.MLKEM768PrivateKey,1024:mlkem.MLKEM1024PrivateKey}
    authority=ed25519.Ed25519PrivateKey.generate()
    name=lambda s:x509.Name([x509.NameAttribute(x509.NameOID.COMMON_NAME,s)])
    start=datetime(2026,1,1,tzinfo=timezone.utc)
    for i in range(n):
        key=pair[level].generate()
        kid=x509.SubjectKeyIdentifier.from_public_key(key.public_key())
        usage=x509.KeyUsage(False,False,True,False,False,False,False,None,None)
        cert=(x509.CertificateBuilder().serial_number(i+1).issuer_name(name("Local lab"))
              .subject_name(name("Fixture "+str(level)+"-"+str(i))).public_key(key.public_key())
              .not_valid_before(start).not_valid_after(start+timedelta(days=365))
              .add_extension(kid,False).add_extension(usage,True).sign(authority,None))
        leaf=x509.load_der_x509_certificate(cert.public_bytes(Encoding.DER))
        authority.public_key().verify(leaf.signature,leaf.tbs_certificate_bytes)
        yield leaf.extensions.get_extension_for_class(x509.SubjectKeyIdentifier).value.digest,leaf.public_key(),key

def recipient(ident,pub,cek):
    secret,ct=pub.encapsulate()
    alg=seq(oid('6086480165030404'+{1088:'02',1568:'03'}[len(ct)]))
    wrap=seq(oid('60864801650304012d'))
    kl=field(2,b'\x20')
    kek=HKDF(hashes.SHA256(),32,b'',seq(wrap,kl)).derive(secret)
    ri=seq(field(2,b'\0'),field(128,ident),alg,field(4,ct),
           seq(oid('2a864886f70d010910031c')),kl,wrap,field(4,aes_key_wrap(kek,cek)))
    return field(164,oid('2a864886f70d0109100d03'),ri)

def encode(group,message):
    cek=AESGCM.generate_key(bit_length=256)
    nonce=urandom(12)
    encrypted=AESGCM(cek).encrypt(nonce,message,b'')
    alg=seq(oid('60864801650304012e'),seq(field(4,nonce),field(2,b'\x10')))
    info=seq(oid('2a864886f70d010701'),alg,field(128,encrypted[:-16]))
    items=sorted(recipient(i,p,cek) for i,p,_ in group)
    obj=seq(field(2,b'\0'),field(49,*items),info,field(4,encrypted[-16:]))
    return seq(oid('2a864886f70d0109100117'),field(160,obj)),list(map(len,items))
