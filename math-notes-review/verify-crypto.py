"""Recheck Papers 21 through 24 offline using Python 3.11 or later."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STUDIES = (
    '21-nonce-reservations', '22-signed-approvals',
    '23-encrypted-ranges', '24-archive-proofs',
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
    print('Papers 21 through 24 passed offline checks.')


if __name__ == '__main__':
    main()
