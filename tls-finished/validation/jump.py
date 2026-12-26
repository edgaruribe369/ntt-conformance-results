"""Check the closed form on an integer grid and exactly at the switch."""
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from shared import simulate
from study import flights
from reserved import Pipeline
from three_lanes import final_bound

full,resumed,_ = flights("direct")
x,y,z = zip(full,full,resumed)
a,b,c = [F(8000*l,1200) for l in (x[0],x[2],z[0])]
switch = 8000*y[0]/a
assert switch == F(12187200,1387)
for d in [*range(8500,9501),switch,switch-F(1,10**12),switch+F(1,10**12)]:
    d=F(d)
    s,t = [8000*l/d for l in (y[0],y[2])]
    assert 2*s<a+b and t>2*c and s>c
    expected = 2*a+b+t+c+c*int(s<=a)
    result = simulate([0]*3,x,y,z,1200,d)
    assert result.worst_delay([0]*3)/result.scale==expected
print("1004 switch checks passed")
p = Pipeline([0],[2],[3],[5],[True],7)
assert p.worst(1,1,1,10**30,True).declines==(0,)
assert final_bound([0],[2],[3],[5],[True],10**30,7,1,1,1,0).declines==(0,)
