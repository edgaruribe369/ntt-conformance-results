"""Offline checks for Paper 18, two development traces and the follow-up run."""
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'18-delayed-counts'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    rows=(ROOT/'SHA256SUMS').read_text().splitlines()
    for line in rows:
        expected,name=line.split('  ',1)
        if sha256((ROOT/name).read_bytes()).hexdigest()!=expected:
            raise ValueError(f'File differs from manifest: {name}')
    print('Verified',len(rows),'files',flush=True)
    for task in ('binary','band','flow','lift','evidence','replay','figure'):
        print(task,flush=True)
        subprocess.run([sys.executable,'-B',task+'.py'],check=True,cwd=WORK)
    print('All Paper 18 checks passed.')


if __name__=='__main__':
    main()
