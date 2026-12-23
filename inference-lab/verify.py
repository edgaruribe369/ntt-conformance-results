# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run the offline checks. Does not download data, train, or overwrite results."""
from pathlib import Path
import subprocess, sys, math, json

HERE = Path(__file__).resolve().parent

def compare(a,b,loc):
    if type(a)!=type(b):
        raise AssertionError(loc+' type')
    if isinstance(a,dict):
        if set(a)!=set(b): raise AssertionError(loc+' keys')
        for k,v in a.items(): compare(v,b[k],loc+'/'+k)
    elif isinstance(a,list):
        if len(a)!=len(b): raise AssertionError(loc+' length')
        for i,v in enumerate(a): compare(v,b[i],loc+'/'+str(i))
    elif isinstance(a,float):
        if not math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-9): raise AssertionError(loc)
    elif a!=b: raise AssertionError(loc)

if __name__ == '__main__':
    suites={'two-round':['four','suffix','rounds','transition','aliases'],
            'causal-padding':['padding','swap'],'shared-checks':['verification','routing'],
            'precision-menus':['geometry','verify'],
            'count-privacy':['pairs','transcript','costs'],
            'reference-reuse':['finite','noise','batch','check','router'],
            'multigroup-routing':['verify_filter','window','verify_pair','reduced','manycheck','check_many','shift'],
            'tls-padding':['bonus','compare','certificate','paired'],
            'record-order':['game','audit','compact'],'pooled-replies':['alloc','ordered'],
            'record-sizing':['interval','compare_policies']}
    for folder,names in suites.items():
        work=HERE/folder
        for test in names:
            expected=work/('results.json' if test=='padding' else test+'-results.json')
            if test=='compare_policies':
                expected=work/'comparison.json'
            args=[sys.executable,'-B',test+'.py']
            if folder=='precision-menus' and test=='verify':
                args.append('--lp')
                expected=work/'checks.json'
            output=subprocess.check_output(args,cwd=work)
            compare(json.loads(output),json.loads(expected.read_bytes()),folder+'/'+test)
            print('PASS',folder,test,'identical bytes' if output==expected.read_bytes() else 'within tolerance',flush=True)
    print('All offline tests passed. Training and timing have separate instructions.')
