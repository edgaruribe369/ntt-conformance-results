# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One delayed release per W requests. Separate release gate only."""
import csv
import io
import itertools
import json
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

H = '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba'
TABLES = {
    'sweep': ('160444_fidelity_vs_rate',10500,'6511b40d9505fc371e700aeae0932eb1f27b2989514a2889b59347f5d4e7ed32'),
    'tomography': ('172629_full_state_tomography',4500,'6973f8d5bc3d5a44689966450767508148ec3a2562f20bfb6724b58dbe028df1'),
}


def durations(path):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != H:
        raise ValueError('wrong 4TU archive')
    with ZipFile(io.BytesIO(data)) as z:
        for name,(prefix,n,sig) in TABLES.items():
            raw=z.read('charlie_data/20210930/20210930_'+prefix+'_client_link_layer_request_timestamps.csv')
            if sha256(raw).hexdigest()!=sig:
                raise ValueError('table mismatch')
            pairs=[(int(x['egp_create']),int(x['egp_ok'])) for x in
                   csv.DictReader(io.StringIO(raw.decode('ascii')))]
            if (len(pairs)!=n or any(b-a<250 for a,b in pairs) or
                any(c-b<250 for (a,b),(c,d) in zip(pairs,pairs[1:]))):
                raise ValueError('clock or concurrency')
            yield name,[b-a for a,b in pairs]


def run(times, k, window=100, period=19750, delay=250):
    if (window<1 or not period>delay>0 or (k is not None and k<0)
            or any(t<delay for t in times)):
        raise ValueError('timing assumptions')
    ready=total=held=0
    for i,t in enumerate(times):
        n=(t+period-1)//period
        if i<ready or k is None:
            total+=n
        else:
            total+=min(n,k)
            if k==0 or t>k*period+delay:
                held+=1
                total+=1
                ready=i+window
    return total,held


def two_mode(times, window=100, period=19750):
    """Hindsight costs for continuous or reaction-only choices per request."""
    saved=[0]
    for t in times:
        saved.append(max(saved[-1], saved[max(0,len(saved)-window)]+(t-1)//period))
    return sum((t+period-1)//period for t in times)-saved[-1]


def checks():
    cases=plans=0
    for n in range(1,6):
        for ts in itertools.product((1,3,4,5,8),repeat=n):
            for w in (1,2,4):
                allowed=[bits for bits in itertools.product((0,1),repeat=n)
                         if all(sum(bits[i:i+w])<=1 for i in range(n))]
                best=min(sum(1 if x else (t+2)//3 for x,t in zip(bits,ts)) for bits in allowed)
                if two_mode(ts,w,3)!=best:
                    raise ArithmeticError('menu')
                for k in (0,1,2,3,None):
                    count=0
                    held=[]
                    for i,t in enumerate(ts):
                        stop=k if not held or i-held[-1]>=w else None
                        issues=[s for j,s in enumerate(range(0,t,3)) if stop is None or j<stop]
                        count+=len(issues)
                        if not any(s+1<=t<=s+4 for s in issues):
                            held.append(i)
                            count+=1
                    if run(ts,k,w,3,1)!=(count,len(held)):
                        raise ArithmeticError('query timing')
                    plans+=1
                cases+=1
    return dict(stream_window_pairs=cases,policies=plans)


def study(path):
    a,b=list(durations(path))
    grid=range(201)
    chosen=min(grid,key=lambda k:(run(a[1],k)[0],k))
    out=dict(tests=checks(),lifetime_us=20000,delay_us=250,window=100,
             selected_on=a[0],cap_grid=[0,200],selected_cap=chosen,records={})
    for name,t in (a,b):
        def measure(x):
            return dict(n=len(x),always=run(x,None)[0],two_mode=two_mode(x),
                        first_free=run(x,0),selected=run(x,chosen),
                        sensitivity=[[k,*run(x,k)] for k in (20,50,100,150,200)])
        out['records'][name]=dict(all=measure(t),trimmed=measure([u for u in t if u<=10000000]))
    return out


if __name__=='__main__':
    print(json.dumps(study(sys.argv[1]),indent=2))
