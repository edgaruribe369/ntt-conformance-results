# SPDX-License-Identifier: MIT
"""Check the BIO transcript against the sender's qlog, keeping only sizes."""
from pathlib import Path
import subprocess, tempfile, os, json, csv, sys

def varint(header, i):
    n = 1 << (header[i] >> 6)
    return i+n, int.from_bytes(header[i:i+n], 'big') & ((1 << (8*n-2))-1)

def parse_initial(item):
    assert item.startswith('C1200:')
    buf = bytes.fromhex(item.split(':')[1])
    assert (buf[0] >> 4) == 12 and buf[1:5] == bytes([0,0,0,1])
    assert buf[5] == 8 and buf[14] == 0
    dcid = buf[6:14].hex()
    j,n = varint(buf, 15)
    j,l = varint(buf,j+n)
    assert j+l == 1200 and j == 18+n
    return dcid,n,j

def width(x):
    assert 0<=x<16384
    return 1+(x>=64)

def check(log, row):
    group,sni,ch,*fields=row.split()
    h=int(ch[3:])
    assert ch.startswith('H1:') and fields[-1]=='OK'
    initial=[f for f in fields[:fields.index(next(f for f in fields if f.startswith('H2:')))] if f.startswith('C')]
    firstid = parse_initial(initial[0])[0]
    entries=[json.loads(line) for line in (log/(firstid+'_client.sqlog')).read_text().split('\x1e') if line.strip()]
    packets=[e['data'] for e in entries if e.get('name')=='transport:packet_sent' and e['data']['header']['packet_type']=='initial' and any(f['frame_type']=='crypto' for f in e['data']['frames'])]
    frames={0:[],60:[]}
    for packet, item in zip(packets,initial,strict=True):
        dcid,n,j=parse_initial(item)
        hdr=packet['header']
        assert hdr['dcid']==dcid
        assert n==len(bytes.fromhex(hdr.get('token',{}).get('raw',{}).get('data','')))
        frame,*other=packet['frames']
        assert frame['frame_type']=='crypto'
        assert all(f['frame_type']=='padding' for f in other)
        off=frame['offset']
        assert off==sum(frames[n])
        length=frame['payload_length']
        assert 1+width(off)+width(length)==frame['length']
        padding=sum(f['length'] for f in other)
        assert 1200-j-16-frame['length']-length-padding==4
        frames[n].append(length)
    for n,parts in frames.items():
        assert sum(parts)==h
        assert all(sz==1157-n+(k==0) for k,sz in enumerate(parts[:-1]))
        assert len(parts)==1+max(0,(h-(1158-n)+(1156-n))//(1157-n))
    return group,int(sni),h,len(frames[0]),len(frames[60]),' '.join(map(str,frames[0])),' '.join(map(str,frames[60]))

def main():
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        base=Path(__file__).resolve().parent
        (Path(tmp)/"measure.c").write_bytes((base/"measure.c").read_bytes())
        raw=subprocess.check_output(['bash',str(base/'trial.sh')],cwd=tmp,env=dict(os.environ,QLOGDIR=tmp),text=True)
        rows=[check(Path(tmp),r) for r in raw.splitlines()]
        assert len(rows)==126 and len(set(rows))==126
        out=csv.writer(sys.stdout,lineterminator='\n')
        out.writerow('groups sni_bytes hello_bytes pre_count post_count pre_crypto post_crypto'.split())
        out.writerows(rows)

if __name__=='__main__':
    main()
