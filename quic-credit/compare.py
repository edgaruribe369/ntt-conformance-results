"""Offline planning over the study catalogue or a list of server UDP budgets."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from paths import paths,initial
from policy import solve
from fractions import Fraction

def describe(m,L,r,servers):
    if not (1200<=m<=1472 and L>0 and r>=1):
        raise ValueError("M must be 1200..1472, penalty and support must be positive")
    base=initial(1377,m)
    if servers:
        if min(servers)<=0:
            raise ValueError("expected positive server sizes")
        ds={initial(1377,m,(s+2)//3) if s<=10*m else None for s in servers}
    else:
        ds={row[-1] for row in paths() if row[0]==m}
    print("Client minimum",base,"bytes. Distinct reachable thresholds",sorted(ds-{None}))
    print("Any window-limited cases?", None in ds)
    for cap in (1,r,None):
        val,p=solve(base,ds,L,cap)
        print("Support",cap or 'unrestricted',"worst expected regret",str(val),
              "approx",round(float(val),4))
        for total,mass in p.items():
            k=(total+m-1)//m
            size,more=divmod(total,k)
            payloads=[size+1]*more+[size]*(k-more)
            assert min(payloads)>=1200 and max(payloads)<=m and sum(payloads)-49*k>=1377
            print(" ",str(mass),"probability of",total,"UDP bytes in",payloads)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument("cap",type=int)
    p.add_argument("penalty",type=Fraction)
    p.add_argument("--support",type=int,default=2)
    p.add_argument("--server",nargs="+",type=int,help="total server UDP bytes per scenario")
    args=p.parse_args()
    try:
        describe(args.cap,args.penalty,args.support,args.server)
    except ValueError as e:
        p.error(str(e))
