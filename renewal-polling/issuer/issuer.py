# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Call pinned Go timing routines on local fixtures. No requests, keys, or orders."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

REV = '68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57'
SOURCES = {
    'core/objects.go': 'fe7e52a827b386750f80c619b0b52842137c32bfe6389f8f363af85ae35bc41b',
    'wfe2/wfe.go': 'd537a21155f42e1a1732c1b62d1371b9a9d3a8d38f039ec4bde51c335a856520',
}

def extract(path, signatures):
    b = (Path(sys.argv[1])/path).read_bytes()
    if sha256(b).hexdigest() != SOURCES[path]:
        raise ValueError("unexpected upstream file " + path)
    src = b.decode("utf-8")
    for sig in signatures:
        start = src.index('\n'+sig)
        yield src[start:src.index('\n}',start)+2]

def run():
    src = ['''package main
import ("fmt"; "time"; "strconv")
type cell float64
var rand cell
func (v cell) Float64() float64 { return float64(v) }
''']
    src.extend(extract('core/objects.go', ['type SuggestedWindow struct',
        'type RenewalInfo struct','func RenewalInfoSimple(']))
    src.extend(extract('wfe2/wfe.go',['func jitterRetryHeader(']))
    src.append('''
func main() {
    for i:=0; i<8640; i++ {
        rand = cell((float64(i)+0.5)/8640)
        j,err := strconv.Atoi(jitterRetryHeader(6*time.Hour))
        if err!=nil || j!=17280+i { panic("unexpected jitter bin") }
    }
    for _,hours := range []int64{160,1080,1536,2160} {
        for _,lag := range []int64{0,3600} {
            a := time.Unix(lag,0).UTC()
            b := time.Unix(3600*hours-1,0).UTC()
            w := RenewalInfoSimple(a,b).SuggestedWindow
            fmt.Println(hours,lag,w.Start.Unix(),w.End.Unix())
        }
    }
}''')
    with tempfile.TemporaryDirectory(dir='.') as d:
        td = Path(d).resolve()
        (td/'timing.go').write_text('\n'.join(src))
        env = dict(os.environ, GOPROXY='off', GOSUMDB='off', GO111MODULE='off',
                   GOTOOLCHAIN='local', CGO_ENABLED='0', GOTMPDIR=str(td))
        v = subprocess.check_output(['go','run','timing.go'], cwd=td, env=env, text=True)
    rows = []
    for s in v.splitlines():
        h, b, x, y = map(int,s.split())
        L = 3600*h
        mid = L-1-(L-b)//(2 if h<240 else 3)
        assert x+y == 2*mid and 50*(y-x)==L-b
        rows.append(dict(hours=h, lag=b, start=x, end=y))
    assert len(rows) == 8
    return dict(revision=REV, sha256=SOURCES, header_midpoints=8640, windows=rows)

if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
