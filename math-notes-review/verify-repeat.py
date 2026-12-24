"""Offline checks for Paper 19 on repeated restore audits."""
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'19-repeat-audits'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    rows=(ROOT/'SHA256SUMS').read_text().splitlines()
    for line in rows:
        expected,name=line.split('  ',1)
        if sha256((ROOT/name).read_bytes()).hexdigest()!=expected:
            raise ValueError(f'File differs from manifest: {name}')
    print('Verified',len(rows),'files',flush=True)
    for task in ('overlap','static','paired','frontier','large','analysis','independent','check_draws','gate','examples','diagnose','plot'):
        print(task,flush=True)
        subprocess.run([sys.executable,'-B',task+'.py'],check=True,cwd=WORK)
    print('All Paper 19 checks passed.')


if __name__=='__main__':
    main()
