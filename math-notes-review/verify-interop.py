"""Offline checks for Paper 20 on interoperability reports."""
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'20-interop-matrices'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    rows=(ROOT/'SHA256SUMS').read_text().splitlines()
    for line in rows:
        expected,name=line.split('  ',1)
        if sha256((ROOT/name).read_bytes()).hexdigest()!=expected:
            raise ValueError(f'File differs from manifest: {name}')
    print('Verified',len(rows),'files',flush=True)
    for task in ('lab/verify', 'systematic', 'batches', 'independent', 'cover_check', 'study', 'test_reports'):
        print(task,flush=True)
        subprocess.run([sys.executable,'-B',task+'.py'],check=True,cwd=WORK)
    print('All Paper 20 checks passed.')


if __name__=='__main__':
    main()
