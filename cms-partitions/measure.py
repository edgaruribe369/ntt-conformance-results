"""Generate fixtures locally. Only recipient counts and wire lengths leave this process."""
# SPDX-License-Identifier: MIT
import csv,subprocess,sys,tempfile
from pathlib import Path
from datetime import datetime,timezone,timedelta
from cryptography import x509
from cryptography.hazmat.primitives.asymmetric import rsa
from cryptography.hazmat.primitives import hashes,serialization as ser
from fixture import keys,encode
from plan import length,OLD,NEW,HIGH
from validation.check_der import check,_Reader

PAYLOADS=(1,127,128,255,256,1024,1424,1799,1800,4096,5837,16384,19137,55296,65535,65536,1048576)

def control(i,folder):
    k=rsa.generate_private_key(public_exponent=65537,key_size=3072)
    name=x509.Name([x509.NameAttribute(x509.NameOID.COMMON_NAME,'Control '+str(i))])
    now=datetime(2026,1,1,tzinfo=timezone.utc)
    c=(x509.CertificateBuilder().issuer_name(name).subject_name(name).serial_number(i+1)
       .not_valid_before(now).not_valid_after(now+timedelta(days=365)).public_key(k.public_key())
       .add_extension(x509.SubjectKeyIdentifier.from_public_key(k.public_key()),False)
       .sign(k,hashes.SHA256()))
    path=folder/('cert%d.pem'%i)
    path.write_bytes(c.public_bytes(ser.Encoding.PEM))
    return str(path),k

def cms(args,data):
    return subprocess.run(['openssl','cms']+args,input=data,stdout=subprocess.PIPE,check=True).stdout

def rsa_wire(certs,message,folder):
    args=['-encrypt','-binary','-keyid','-aes-256-gcm','-outform','DER']
    for cert,_ in certs:
        args+=['-recip',cert,'-keyopt','rsa_padding_mode:oaep','-keyopt','rsa_oaep_md:sha256',
               '-keyopt','rsa_mgf1_md:sha256']
    wire=cms(args,message)
    ci=_Reader(wire).child()
    ci.get(6)
    auth=ci.child(160).child()
    auth.expect(2,b'\x00')
    recips=auth.get(49)
    assert len(recips)==OLD*len(certs)
    for i in range(0,len(recips),OLD):
        z=_Reader(recips[i:i+OLD])
        item=z.child()
        z.finish()
        item.expect(2,b'\x02')
        assert len(item.get(128))==20
        assert item.get(48).startswith(bytes.fromhex('06092a864886f70d010107'))
        assert len(item.get(4))==384
        item.finish()
    path=folder/'local.der'
    path.write_bytes(wire)
    cert,k=certs[-1]
    key=k.private_bytes(ser.Encoding.PEM,ser.PrivateFormat.PKCS8,ser.NoEncryption())
    plain=cms(['-decrypt','-binary','-inform','DER','-in',str(path),'-recip',cert,
               '-inkey','/dev/stdin'],key)
    assert plain==message
    return wire

def main():
    if not __debug__: raise SystemExit('enable assertions')
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('payload rsa3072 mlkem768 mlkem1024 recipient_bytes der_bytes decryptions'.split())
    left=list(keys(39,768))
    right=list(keys(39,1024))
    with tempfile.TemporaryDirectory(dir='.') as path:
        folder=Path(path)
        certs=[]
        for n in range(1,40):
            certs.append(control(n,folder))
            for p in PAYLOADS:
                msg=bytes(p)
                wire=rsa_wire(certs,msg,folder)
                assert len(wire)==length(p,n*OLD)
                out.writerow([p,n,0,0,n*OLD,len(wire),1])
                for i,j in [(n,0),(0,n)]:
                    measure(i,j,p,left,right,out)
    for i,j in [(1,5),(5,1),(3,3),(6,6),(19,20)]:
        for p in PAYLOADS:
            measure(i,j,p,left,right,out)

def measure(i,j,p,left,right,out):
    msg=bytes(p)
    g=left[:i]+right[:j]
    wire,widths=encode(g,msg)
    assert sorted(widths)==[NEW]*i+[HIGH]*j
    assert len(wire)==length(p,sum(widths))
    assert cms(['-cmsout','-inform','DER','-outform','DER'],wire)==wire
    verified=check(wire,{ident:key for ident,_,key in g},msg)
    out.writerow([p,0,i,j,sum(widths),len(wire),verified])

if __name__=='__main__':
    main()
