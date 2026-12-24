"""Run from the mathematics collection with Python 3.11+ in normal mode."""
import csv
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
NINE = ROOT / '09-certified-attention'
TEN = ROOT / '10-replay-budgets'


def run(folder, *args):
    print('Checking',folder.name,*args,flush=True)
    subprocess.run([sys.executable,'-B',*args],cwd=folder,check=True)


def verify():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise RuntimeError('Verification requires assertions')
    with (ROOT/'screening-5.csv').open(encoding='utf-8') as f:
        rows=list(csv.DictReader(f))
    assert [int(r['number']) for r in rows]==list(range(1,223))
    assert {int(r['number']) for r in rows if r['decision']=='selected'}=={140,162}
    if (ROOT/'selection.csv').exists():
        with (ROOT/'selection.csv').open(encoding='utf-8') as f:
            old=list(csv.DictReader(f))
        for a,b in zip(rows,old,strict=True):
            for k in ('number','original_directory','git_tree','source_url'):
                assert a[k]==b[k],(k,a['number'])
    run(NINE,'audit.py')
    run(NINE,'study.py','--check')
    run(NINE,'digits.py','--check','-v')
    run(NINE,'routing.py','--check','-v')
    run(NINE,'batch.py','--check')
    run(NINE,'figures.py','--check')
    run(TEN,'audit.py')
    run(TEN,'study.py','--check')
    print('Both suites, figures and selection checks passed.')
    checks=ROOT/'SHA256SUMS'
    if checks.exists():
        verified=0
        for row in checks.read_text().splitlines():
            digest,name=row.split('  ',1)
            f=ROOT/name
            if f.exists():
                assert sha256(f.read_bytes()).hexdigest()==digest,name
                verified+=1
            elif name.startswith(('09-','10-')):
                raise FileNotFoundError(name)
        print('Checked',verified,'available files against SHA256SUMS.')


if __name__=='__main__':
    verify()
