"""Audit the saved metadata, never treating an omitted read as success. Standard library."""
import argparse
import csv
from collections import Counter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLOOR_MISSES = ((1,3,6,11,20),(2,7,13,16,23),(3,10,12,18,26),
                (4,6,14,22,23),(5,9,12,16,24))
ORDER = ['PyCA','Node crypto','Node WebCrypto','Java JCE','Swift CryptoKit']
COLUMNS = 'writer reader case bytes aad_bytes generation floor authenticated exact eligible'.split()


def audit(rows):
    lengths = [0,1,2,7,8]
    for power in (4,5,6,8,9,10,11,12,13):
        lengths.extend([2**power-1,2**power,2**power+1])
    aad_sizes = (12,15,16,17,31,32,33,129)
    seen = set()
    below = Counter()
    total = 0
    for row in rows:
        w,r,i,n,a,g,f,auth,exact,ok = row
        ident = w,r,i
        if ident in seen or not (0<=w<5 and 0<=r<5 and 0<=i<64):
            raise ValueError('unexpected route or duplicate')
        seen.add(ident)
        # Derive the generation independently from cumulative failure thresholds.
        bucket = (19*i+7*w)%64
        expect = 1+sum(bucket>=bound for bound in FLOOR_MISSES[w])
        if n!=lengths[i%32] or a!=aad_sizes[(i+int(i>=32))%8] or g!=expect:
            raise ValueError('incorrect fixture label')
        if auth!=1 or exact!=1 or f!=2+r or ok!=int(expect>=2+r):
            raise ValueError('invalid outcome')
        below[w,r] += 1-ok
        total += n
    if len(seen)!=1600:
        raise ValueError('missing reads')
    matrix = tuple(tuple(below[w,r] for r in range(5)) for w in range(5))
    if matrix!=FLOOR_MISSES:
        raise ValueError('unexpected matrix')
    return matrix,total


def check(folder):
    versions = json.loads((folder/'versions.json').read_text())
    if versions['order']!=ORDER or not all(versions.get(field) for field in
            ('python','cryptography','pyca_backend','node','node_openssl',
             'java_provider','swift','cryptokit_platform')):
        raise ValueError('missing adapter metadata')
    with (folder/'observations.csv').open(newline='') as f:
        data = csv.reader(f)
        if next(data)!=COLUMNS:
            raise ValueError('unexpected columns')
        rows = [tuple(map(int,line)) for line in data]
    matrix,total = audit(rows)
    for invalid in [rows[:-1], rows+[rows[0]], [(*rows[0][:-1],1-rows[0][-1]), *rows[1:]],
                    [(*rows[0][:7],0,*rows[0][8:]), *rows[1:]]]:
        try:
            audit(invalid)
        except ValueError:
            continue
        raise AssertionError('bad report accepted')
    print('Recorded authenticated exact reads',len(rows),'payload bytes',total)
    print('Below generation floor',sum(map(sum,matrix)),matrix)
    print('Missing, duplicate, wrong policy and unauthenticated report tests passed')
    return matrix


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=HERE)
    check(parser.parse_args().folder)
