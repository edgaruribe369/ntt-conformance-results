"""Recheck Papers 25 through 28 offline using Python 3.11 or later."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STUDIES = (
    '25-restart-contracts', '26-range-contracts',
    '27-proof-contracts', '28-layout-rank',
)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    rows = (ROOT/'SHA256SUMS').read_text().splitlines()
    for line in rows:
        checksum, name = line.split('  ', 1)
        if sha256((ROOT/name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f'File differs from manifest: {name}')
    print('Verified', len(rows), 'files', flush=True)
    for folder in STUDIES:
        print(folder, flush=True)
        subprocess.run([sys.executable, '-B', 'verify.py'], cwd=ROOT/folder, check=True)
    print('Papers 25 through 28 passed offline checks.')


if __name__ == '__main__':
    main()
