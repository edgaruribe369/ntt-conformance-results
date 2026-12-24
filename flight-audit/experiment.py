# SPDX-License-Identifier: MIT
"""Local QUIC over BIO pairs."""
import csv, os, subprocess as sp, sys, tempfile
from pathlib import Path

groups = ['X25519MLKEM768', 'SecP256r1MLKEM768', 'SecP384r1MLKEM1024']
fields = 'profile length mask server ch1 before retry after hrr ch2 second total'.split()
def run(command):
    return sp.check_output(command, text=True, timeout=10)

def one(profile, length, mask, server):
    spec = ':'.join(('*' if mask >> i & 1 else '') + g for i,g in enumerate(groups))
    if profile=='mixed':
        spec += ':X25519:P-256'
    host = 'x'*(length-5)+'.test'
    raw = run(['./measure','cert.pem','key.pem',spec,host,groups[server]]).split()
    assert raw[-2:]==['G'+groups[server],'OK'],raw
    assert raw[0].startswith('H1:') and raw.count('H20:52')==2, raw
    hellos = [int(x[3:]) for x in raw if x.startswith('H1:')]
    replies = [i for i,x in enumerate(raw) if x.startswith('H2:')]
    hrr = int(raw[replies[0]]=='H2:56')
    assert len(replies)==len(hellos)==1+hrr
    first = raw[1:replies[0]]
    a,r,b = (first.count(x) for x in ['C1200:c:0','S91:f','C1200:c:60'])
    assert first==['C1200:c:0']*a+['S91:f']*r+['C1200:c:60']*b and a*r*b>0,raw
    second = raw[replies[0]+1:replies[-1]]
    c = second.count('C1200:c:60')
    if hrr:
        assert second==['S1200:c','H1:'+str(hellos[1])]+['C1200:c:60']*c and c>0,raw
    return (profile,length,mask,server,hellos[0],a,r,b,hrr,hellos[-1] if hrr else 0,c,a+b+c)

def main():
    assert __debug__
    base=Path(__file__).resolve().parent
    os.environ.pop('QLOGDIR',None)
    os.environ.pop('SSLKEYLOGFILE',None)
    orig=Path.cwd()
    with tempfile.TemporaryDirectory(dir=orig) as tmp:
        os.chdir(tmp)
        try:
            run(['cc','-O2','-Wall','-Wextra',str(base/'measure.c'),'-lssl','-lcrypto','-o','measure'])
            names=','.join('DNS:'+'x'*(i-5)+'.test' for i in range(6,44))
            run(['openssl','req','-x509','-newkey','ed25519','-days','1','-nodes',
                 '-keyout','key.pem','-out','cert.pem','-subj','/CN=x.test','-addext','subjectAltName='+names])
            writer=csv.writer(sys.stdout,lineterminator='\n')
            writer.writerow(fields)
            for profile in ['only','mixed']:
                for length in range(6,44):
                    for mask in range(1,8):
                        for server in range(3):
                            writer.writerow(one(profile,length,mask,server))
        finally:
            os.chdir(orig)

if __name__=='__main__':
    main()
