"""Verify every public object from the C fixture using another local binding."""
# SPDX-License-Identifier: MIT
import csv,sys
import cryptography
from cryptography import x509
from cryptography.hazmat.backends.openssl.backend import backend
from cryptography.hazmat.primitives.serialization import load_der_public_key,Encoding

def frame():
    length=int(sys.stdin.buffer.readline())
    assert 0<length<=10_000_000
    blob=sys.stdin.buffer.read(length)
    assert len(blob)==length
    return blob

if not __debug__:
    raise SystemExit("enable assertions")
print(cryptography.__version__,backend.openssl_version_text())
last=None
counts=[0,0]
with open(sys.argv[1]) as f:
    for row in csv.DictReader(f):
        if last!=row['algorithm']:
            last=row['algorithm']
            key=load_der_public_key(frame())
            counts[0]+=1
        data=frame()
        assert len(data)==int(row['der_bytes'])
        obj=x509.load_der_x509_crl(data)
        assert len(obj)==int(row['entries'])
        assert obj.public_bytes(Encoding.DER)==data
        key.verify(obj.signature,obj.tbs_certlist_bytes)
        assert obj.extensions.get_extension_for_class(x509.CRLNumber).value.crl_number==int(row['number'])
        if row['kind']=='delta':
            ext=obj.extensions.get_extension_for_class(x509.DeltaCRLIndicator)
            assert ext.critical and ext.value.crl_number==int(row['base'])
        counts[1]+=1
assert counts==[4,1092] and not sys.stdin.buffer.read(1)
print(counts[1],"signatures verified on parsed TBSCertList bytes")
