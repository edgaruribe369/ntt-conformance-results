"""Serve actual xRead calls from immutable encrypted copies of the public fixture."""
import argparse
import csv
import json
import os
from pathlib import Path
from itertools import accumulate
from tempfile import TemporaryFile, TemporaryDirectory
import cryptography
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from capture import ROOT, NAMES, N, P, execute, build, put


def encrypted(binary, plain, widths, mode):
    # Exactly one fresh key for this one immutable file. Seal each index once.
    key = AESGCM(AESGCM.generate_key(bit_length=256))
    assert all(0 < w <= 16 for w in widths) and sum(widths) == N
    manifest = b'PAGE26\x00' + os.urandom(16) + P.to_bytes(4,'big') + bytes(widths)
    cache = {}
    summary = [[0]*5 for _ in NAMES]
    index = []
    chunks = []
    previous = -1
    with TemporaryFile() as f:
        for j,(first,w) in enumerate(zip(accumulate(widths,initial=0),widths)):
            nonce = j.to_bytes(12,'big')
            aad = manifest + j.to_bytes(4,'big')
            ct = key.encrypt(nonce,plain[first*P:(first+w)*P],aad)
            assert len(ct) == w*P+16
            chunks.append((first,f.tell(),len(ct),nonce,aad))
            if f.write(ct) != len(ct):
                raise IOError('incomplete write')
            index.extend([j]*w)
        f.flush()

        def serve(q,off,size):
            nonlocal previous
            assert off%P==0 and (size==P or (off==0 and size==100))
            sid = q//128
            counter = summary[sid]
            if previous!=q or mode=='call':
                cache.clear()
            previous = q
            j = index[off//P]
            first,ptr,cost,nonce,aad = chunks[j]
            counter[0] += 1
            counter[1] += size
            if j not in cache:
                if mode=='last':
                    cache.clear()
                ct = os.pread(f.fileno(),cost,ptr)
                if len(ct)!=cost:
                    raise IOError('incomplete read')
                cache[j] = key.decrypt(nonce,ct,aad)
                counter[2] += 1
                counter[3] += cost
                counter[4] = max(counter[4],sum(map(len,cache.values())))
            i = off-first*P
            part = cache[j][i:i+size]
            assert part == plain[off:off+size]
            return part

        version,raw,answers = execute(binary,serve)
    return summary, version, raw, answers


def trial(tmp,designs):
    binary,db = build(tmp)
    version,base,correct = execute(binary,lambda q,i,n:db[i:i+n])
    rows = []
    for name,widths in designs:
        for mode in ('call','last','query'):
            counts,v,raw,answers = encrypted(binary,db,widths,mode)
            assert (version,base,correct) == (v,raw,answers)
            rows.extend((name,mode,kind,*t) for kind,t in zip(NAMES,counts))
    return rows, version


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    out = parser.parse_args().output
    out.mkdir()
    with (ROOT.parent/'layouts.csv').open(newline='') as f:
        designs = [(r['design'],tuple(map(int,r['layout'].split()))) for r in csv.DictReader(f)]
    with TemporaryDirectory() as tmp:
        rows,version = trial(Path(tmp),designs)
    put(out/'lab.csv','design,mode,sample,calls,returned,opens,bytes,peak_chunk_bytes',rows)
    (out/'lab-versions.json').write_text(json.dumps(dict(sqlite_reader=version,
        cryptography=cryptography.__version__),indent=2)+'\n')
    print('Calls, returned, opens, bytes',*(sum(r[i] for r in rows) for i in range(3,7)))
    print('Exact match to recorded results:',(out/'lab.csv').read_bytes()==(ROOT/'lab.csv').read_bytes()
          if (ROOT/'lab.csv').exists() else 'initial run')
