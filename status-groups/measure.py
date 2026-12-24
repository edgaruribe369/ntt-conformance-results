# SPDX-License-Identifier: MIT
"""Local signed OCSP size experiment. Python 3.10+, OpenSSL 3.5.
No sockets or external credentials. Use with assertions enabled.
"""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from datetime import datetime, timezone

PROFILE = {
    # (signature AlgorithmIdentifier DER bytes, signature bytes)
    'Ed25519': (7, 64),
    'ML-DSA-44': (13, 2420),
    'ML-DSA-65': (13, 3309),
    'ML-DSA-87': (13, 4627),
}
FIRST = 1 << 124
CA_CONFIG = """[ca]
default_ca = local
[local]
database = index
new_certs_dir = issued
serial = serial
default_md = default
default_days = 1
private_key = ca.key
certificate = ca.pem
policy = simple
[simple]
commonName = supplied
"""

def tlv(n):
    """Single tag octet, canonical length octets, payload."""
    return n+2+(0 if n<128 else (n.bit_length()+7)//8)

def size(alg,n,r=0,reason=False):
    alg_id,sig=PROFILE[alg]
    data=tlv(24 + 17 + tlv(144*n + (22 if reason else 17)*r))
    basic=tlv(data + alg_id + tlv(1+sig))
    return tlv(3+tlv(tlv(11+tlv(basic))))

def counts(alg):
    test=set(range(1,65)) | {127,128,129,512}
    # Size landmarks only. Eight bytes for status type, length, status
    # discriminator and 24-bit OCSP length in the TLS 1.3 extension vector.
    for budget in (16384,65535-8):
        for r in (0,1):
            top=max(n for n in range(1,513) if size(alg,n,r)<=budget)
            test.update([top-1,top,top+1])
    return sorted(test)

def run(path,*args):
    cp=subprocess.run(['openssl',*args],cwd=path,capture_output=True,text=True)
    if cp.returncode:
        raise RuntimeError((args[0],cp.returncode,cp.stderr[-1000:]))
    return cp.stdout,cp.stderr

def issue(path,alg,requests):
    path.mkdir()
    (path/'ca.cnf').write_text(CA_CONFIG,encoding='ascii')
    (path/'issued').mkdir()
    (path/'index').touch()
    (path/'serial').write_text(f'{FIRST:X}\n',encoding='ascii')
    run(path,'req','-x509','-newkey',alg,'-noenc','-keyout','ca.key',
        '-out','ca.pem','-subj','/CN=Test CA','-days','2',
        '-addext','basicConstraints=critical,CA:true',
        '-addext','keyUsage=critical,keyCertSign,cRLSign,digitalSignature')
    run(path,'ca','-batch','-config','ca.cnf','-notext','-out',os.devnull,
        '-infiles',*requests)
    rows=(path/'index').read_text().splitlines()
    serials=[f'{FIRST+i:X}' for i in range(len(requests))]
    assert all(row.startswith('V\t') for row in rows)
    assert [r.split('\t')[3] for r in rows]==serials
    certs=[f'issued/{s}.pem' for s in serials]
    out,_=run(path,'verify','-CAfile','ca.pem','-no-CApath','-no-CAstore',*certs)
    assert out.splitlines()==[f'{cert}: OK' for cert in certs]
    return certs

def revoke(path,r,reason=False):
    rows=(path/'index').read_text().splitlines()
    now=datetime.now(timezone.utc).strftime('%y%m%d%H%M%SZ')
    for i in range(r):
        cells=rows[i].split('\t')
        cells[0],cells[2]='R',now+(',keyCompromise' if reason else '')
        rows[i]='\t'.join(cells)
    (path/'status').write_text('\n'.join(rows)+'\n')

def second_read(path,n,r,reason):
    from cryptography import x509
    from cryptography.x509 import ocsp
    ca=x509.load_pem_x509_certificate((path/'ca.pem').read_bytes())
    obj=ocsp.load_der_ocsp_response((path/'out.der').read_bytes())
    assert obj.response_status==ocsp.OCSPResponseStatus.SUCCESSFUL
    assert obj.signature_algorithm_oid==ca.signature_algorithm_oid
    ca.public_key().verify(obj.signature,obj.tbs_response_bytes)
    assert not obj.certificates and not obj.extensions
    entries=list(obj.responses)
    assert len(entries)==n
    for j,e in enumerate(entries):
        assert e.serial_number==FIRST+j
        assert e.hash_algorithm.name=='sha256'
        assert e.next_update_utc>e.this_update_utc
        assert e.certificate_status.name==('REVOKED' if j<r else 'GOOD')
        assert e.revocation_reason==(x509.ReasonFlags.key_compromise if reason and j<r else None)

def batch(path,alg,certs,r,reason=False):
    n=len(certs)
    selection=['-issuer','ca.pem','-sha256','-no_nonce']
    all_certs=[x for cert in certs for x in ('-cert',cert)]
    run(path,'ocsp','-index','status','-CA','ca.pem','-rsigner','ca.pem',
        '-rkey','ca.key','-resp_no_certs','-nmin','60','-resp_key_id',
        *selection,*all_certs,'-respout','out.der')
    actual=(path/'out.der').stat().st_size
    assert actual==size(alg,n,r,reason),(alg,n,r,actual,size(alg,n,r,reason))
    second_read(path,n,r,reason)
    # Provide issuer separately because its certificate was omitted.
    verify=['ocsp','-respin','out.der','-CAfile','ca.pem','-verify_other','ca.pem',
            '-no-CApath','-no-CAstore',*selection]
    out,err=run(path,*verify,*all_certs)
    assert err.strip()=='Response verify OK',err
    status=['revoked']*r+['good']*(n-r)
    assert [line for line in out.splitlines() if line.startswith('issued/')]==[
        f'{cert}: {label}' for cert,label in zip(certs,status,strict=True)]
    assert out.count('Next Update:')==n
    # Separate single-leaf query for last item, also first if revoked.
    one,err=run(path,*verify,'-cert',certs[-1],'-resp_text')
    assert err.strip()=='Response verify OK',err
    assert f'{certs[-1]}: {status[-1]}\n' in one
    assert one.count('Hash Algorithm: sha256')==n
    assert one.count('Cert Status: good')==n-r and one.count('Cert Status: revoked')==r
    assert 'OCSP Nonce' not in one and 'Certificate:\n' not in one
    assert 'Signature Algorithm: '+alg.upper() in one
    if 0<r<n:
        bad,err=run(path,*verify,'-cert',certs[0])
        assert err.strip()=='Response verify OK' and f'{certs[0]}: revoked\n' in bad
    assert one.split('Signature Algorithm:',1)[0].count('Reason: keyCompromise')==(r if reason else 0)
    return alg,n,r,'keyCompromise' if reason else 'absent',actual,size(alg,n,r,reason)

def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    version,_=run(Path.cwd(),'version')
    print(version.strip(),file=sys.stderr)
    rows=[]
    with TemporaryDirectory(dir=Path.cwd()) as tmp:
        root=Path(tmp)
        requests=[]
        for i in range(512):
            csr=f'{i}.csr'
            run(root,'req','-new','-newkey','Ed25519','-noenc','-keyout',os.devnull,
                '-out',csr,'-subj',f'/CN=leaf{i}')
            requests.append('../'+csr)
        for alg in PROFILE:
            path=root/alg
            certs=issue(path,alg,requests)
            for r in (0,1):
                revoke(path,r)
                rows.extend(batch(path,alg,certs[:n],r) for n in counts(alg))
            for reason,rs,ns in [(False,(8,9),(9,10)),(True,(6,7),(7,8))]:
                for r in rs:
                    revoke(path,r,reason)
                    rows.extend(batch(path,alg,certs[:n],r,reason) for n in ns)
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['issuer','count','revoked','reason','der_bytes','predicted_bytes'])
    writer.writerows(rows)

if __name__=='__main__':
    main()

