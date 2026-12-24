# SPDX-License-Identifier: MIT
from study import read_sizes

def t(x):
    return x+2+(0 if x<128 else (x.bit_length()+7)//8)

def record(c):
    return t(13+t(111+t(c)))

data=read_sizes()
assert len(data)==240
for (n,u,v),size in data.items():
    e=t(11+32+t(n))
    h=u*record(1088)+v*record(1568)
    assert t(13+t(t(3+t(h)+e+18)))==size
    a=data[n,1,0]-1224
    assert a==data[n,0,1]-1704 and size>=a+h
    rho=max(data[n,2,0]-2448,data[n,1,1]-2928,data[n,0,2]-3408)-a
    assert a>rho>=0 and 4*rho*(a+1704)**2<=1224*(a-rho)**2
print("All 240 encodings and robust decision inequalities verified.")
