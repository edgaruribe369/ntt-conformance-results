"""Check the Paper 17 companion and both saved service runs offline."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
LIVE=ROOT/'17-finite-telemetry'/'live'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    rows=(ROOT/'SHA256SUMS').read_text().splitlines()
    for row in rows:
        digest,name=row.split('  ',1)
        if sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'File differs from manifest: {name}')
    print('Verified',len(rows),'files',flush=True)
    for cmd in ('audit_total.py','joint.py','binary.py','carry.py','uncertain.py',
                'protocol.py','summary.py','summary.py repeat','timed.py','bench/compare.py'):
        print(cmd,flush=True)
        subprocess.run([sys.executable,'-B',*cmd.split()],cwd=LIVE,check=True)
    if (LIVE/'trace'/'checks.csv').read_bytes()!=(LIVE/'repeat'/'checks.csv').read_bytes():
        raise ValueError('Different validation-only results in the repeat')
    print('All companion checks passed.')


if __name__=='__main__':
    main()
