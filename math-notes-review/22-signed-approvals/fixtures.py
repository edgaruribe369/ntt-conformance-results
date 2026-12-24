"""Deterministic, generated application inputs. No private key material."""
from hashlib import sha256

N=192
QUOTA=8


def schedule(c):
    """Return tuples (group, principal, epoch, timestamp) for change c."""
    result=[]
    for g in range(4):
        for j,i in enumerate((2*g,2*g,2*g+1,8+g,8+(g+1)%4)):
            d=sha256(f'fixture22/{c}/{g}/{j}'.encode('ascii')).digest()
            epoch=j if j<2 else d[0]%2
            result.append((g,i,epoch,96+int.from_bytes(d[1:5],'big')%9))
    return result


def model(rows):
    return dict(anchor=[-4,4],domains=[[-4,4] for _ in range(4)],
                receipts=[[g,i,t,90+10*e,100+10*e] for g,i,e,t in rows])


def large():
    # Twelve pairs of clocks, four shared principals. Every group always
    # has two guaranteed private approvals, plus one on its preferred side.
    k=10**12
    rows=[]
    for g in range(24):
        rows.extend([[g,3*g+i,0,-k,k+1] for i in range(2)])
        a,b=(-k,1) if g%2==0 else (1,k+1)
        rows.extend([[g,3*g+2,0,a,b],[g,72+(g//2)%4,0,a,b]])
    return dict(anchor=[-k,k],domains=[[-k,k] for _ in range(24)],receipts=rows)

