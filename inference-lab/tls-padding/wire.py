# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local TLS 1.3 record sizing with two signatures per synthetic item."""
import argparse, datetime, itertools, json, random, ssl, sys, tempfile
from fractions import Fraction as F
from pathlib import Path
from math import prod
import cryptography
from cryptography import x509
from cryptography.hazmat.primitives import hashes, serialization as ser
from cryptography.hazmat.primitives.asymmetric import ec, ed25519, mldsa
from cryptography.hazmat.backends.openssl import backend
import compare
HERE=Path(__file__).resolve().parent
SUITES=('plain_size','fixed','product','balanced','full','scaled')
L,H=9+3373,9+2*3373
REPEATS=128
SEED=20261222
Q=(65,75,85,95)
CASES={'matched':Q,'common_factor':(52,60,68,76),'mixed':(75,65,90,85),'ten':(56,)*10}
DOMAIN=b'record-size experiment v1\x00'

def check(ok,reason):
    if not ok:raise RuntimeError(reason)

def connection():
    name='receipt.invalid'
    key=ec.generate_private_key(ec.SECP256R1())
    entity=x509.Name([x509.NameAttribute(x509.NameOID.COMMON_NAME,name)])
    now=datetime.datetime.now(datetime.timezone.utc)
    cert=(x509.CertificateBuilder().subject_name(entity).issuer_name(entity)
          .public_key(key.public_key()).serial_number(x509.random_serial_number())
          .not_valid_before(now-datetime.timedelta(hours=1))
          .not_valid_after(now+datetime.timedelta(hours=1))
          .add_extension(x509.SubjectAlternativeName([x509.DNSName(name)]),False)
          .add_extension(x509.BasicConstraints(ca=False,path_length=None),True)
          .add_extension(x509.ExtendedKeyUsage([x509.ExtendedKeyUsageOID.SERVER_AUTH]),False)
          .sign(key,hashes.SHA256()).public_bytes(ser.Encoding.PEM))
    s=ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    s.num_tickets=0
    c=ssl.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    c.load_verify_locations(cadata=cert.decode('ascii'))
    c.verify_flags|=ssl.VERIFY_X509_PARTIAL_CHAIN
    check(c.check_hostname and c.verify_mode==ssl.CERT_REQUIRED,'verification')
    for ctx in s,c:
        ctx.minimum_version=ctx.maximum_version=ssl.TLSVersion.TLSv1_3
    with tempfile.TemporaryDirectory() as tmp:
        pem=Path(tmp)/'local.pem'
        pem.touch(mode=0o600)
        pem.write_bytes(cert+key.private_bytes(ser.Encoding.PEM,ser.PrivateFormat.PKCS8,ser.NoEncryption()))
        s.load_cert_chain(str(pem))
    ci,co,si,so=(ssl.MemoryBIO() for i in range(4))
    client=c.wrap_bio(ci,co,server_hostname=name)
    server=s.wrap_bio(si,so,server_side=True)
    done=set()
    for _ in range(12):
        for peer,src,dst in [(client,co,si),(server,so,ci)]:
            if peer not in done:
                try:
                    peer.do_handshake()
                    done.add(peer)
                except ssl.SSLWantReadError:pass
            if src.pending:dst.write(src.read())
        if len(done)==2:break
    check(len(done)==2 and client.version()=='TLSv1.3','handshake')
    check(not any(x.pending for x in (ci,co,si,so)),'handshake traffic')
    check(client.getpeercert(binary_form=True)==x509.load_pem_x509_certificate(cert).public_bytes(ser.Encoding.DER),'test certificate')
    def transfer(frame):
        check(server.write(frame)==len(frame),'write')
        raw=so.read()
        check(raw[:3]==b'\x17\x03\x03' and int.from_bytes(raw[3:5],'big')+5==len(raw),'one record')
        check(len(raw)==len(frame)+22,'observed TLS expansion')
        ci.write(raw)
        got=client.read(16384)
        check(got==frame and not client.pending() and not ci.pending,'round trip')
        return len(raw),got
    return client.cipher()[0],transfer

def scale_laws(p,q):
    z=[s*prod(q[:i]+q[i+1:]) for i,s in enumerate(p)]
    single=sum((1-x)*prod(q[:i]+q[i+1:]) for i,x in enumerate(q))
    h=(prod(2-x for x in q)+3*prod(q)+2*single)/4
    return [(1-h*(u+v)+u*v,h*u-u*v,h*v-u*v,u*v) for u,v in itertools.product(z,repeat=2)]

def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--controllers',type=Path,default=HERE.parent/'multigroup-routing')
    parser.add_argument('--heterogeneous',action='store_true')
    args=parser.parse_args()
    wide=tuple(range(50,100,5)) if args.heterogeneous else (70,)*10
    scenarios={'ten':tuple(4*x//5 for x in wide)} if args.heterogeneous else CASES
    sys.path.insert(0,str(args.controllers.resolve()))
    import pair,balanced,bonus
    compare.pair,compare.balanced=pair,balanced
    e=ed25519.Ed25519PrivateKey.generate()
    m=mldsa.MLDSA65PrivateKey.generate()
    ep,mp=e.public_key(),m.public_key()
    cipher,transfer=connection()
    data=random.Random(SEED)
    coins=[random.Random(SEED+j+1) for j in range(3)]
    cases={}
    count=verified=messages=0
    for key,rates in scenarios.items():
        banks=Q if key!='ten' else wide
        G=len(banks)
        p,q=[[F(v,100) for v in row] for row in (rates,banks)]
        laws,lo,hi=compare.laws(p,q)
        laws['plain_size']=[((1-u)*(1-v),u*(1-v),v*(1-u),u*v) for u,v in itertools.product(p,repeat=2)]
        laws['fixed']=[(F(1),F(0),F(0),F(0))]*G**2
        laws['scaled']=scale_laws(p,q)
        total={k:0 for k in SUITES}
        for labels in itertools.product(range(G),repeat=2):
            for _ in range(REPEATS):
                live=tuple(int(data.randrange(100)<rates[g]) for g in labels)
                refs=[[int(data.randrange(100)<r) for _ in range(2)] for r in banks]
                first=tuple(int(x and all(refs[g][i] for g in range(G) if g!=labels[i]))
                           for i,x in enumerate(live))
                masks=[live,(0,0),first,balanced.release(labels,live,refs,coins[0]),
                       pair.release(labels,live,refs,coins[1]),bonus.release(labels,live,refs,coins[2])]
                for j,x in enumerate(live):
                    count+=1
                    header=count.to_bytes(8,'big')+bytes([2-x])
                    items=[DOMAIN+header+bytes([k]) for k in range(2-x)]
                    messages+=len(items)
                    body=header+b''.join(e.sign(b'E'+item)+m.sign(b'M'+item) for item in items)
                    check(len(body)==(L if x else H),'signature size')
                    for k,y in zip(SUITES,masks):
                        check(y[j]<=x,'no truncation')
                        size,got=transfer(body.ljust(L if y[j] else H,b'\0'))
                        total[k]+=size
                        check(got[:9]==header and not any(got[len(body):]),'framing')
                        for t,item in enumerate(items):
                            start=9+t*3373
                            ep.verify(got[start:start+64],b'E'+item)
                            mp.verify(got[start+64:start+3373],b'M'+item)
                            verified+=2
        cases[key]={}
        for k in SUITES:
            rows=laws[k]
            diameter=compare.diameter(rows)
            shorts=sum(r[1]+r[2]+2*r[3] for r in rows)/(2*len(rows))
            expected=H+22-(H-L)*shorts
            if k in ('balanced','product','full','scaled') and key=='matched':check(diameter==0,'law')
            if k in ('product','scaled') and key in ('common_factor','ten'):check(diameter==0,'scale')
            if k in ('balanced','scaled'):check(diameter<=1-(1-max(abs(x-y) for x,y in zip(p,q)))**4,'envelope')
            cases[key][k]=dict(total_record_bytes=total[k],mean_record_bytes=total[k]/(2*REPEATS*G**2),
                 expected_record_bytes=round(float(expected),9),tv_diameter=round(float(diameter),12))
    check(verified==messages*2*len(SUITES),'verification count')
    return dict(scope='Synthetic in-memory TLS. One response per write. Each item requires two signatures. All policies use TLS, including unpadded plain_size. No session setup, IP headers, or timing in record costs. TV and expected bytes are computed by exact rational summation before rounding.',
       runtime=dict(tls=ssl.OPENSSL_VERSION,cipher=cipher,signing_backend=backend.openssl_version_text(),cryptography=cryptography.__version__),
       seed=SEED,four_group_reference_percent=Q,ten_group_reference_percent=wide,live_percent=scenarios,repetitions_per_ordered_pair=REPEATS,
       responses=count,items=messages,signatures_created=2*messages,signatures_verified=verified,
       tls_records=count*len(SUITES),short_record=L+22,long_record=H+22,results=cases)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
