from fractions import Fraction as F
from os_photonics.memory_pair import solve

base = dict(histories_K=[[0,1,2],[0,0,0]],retention=[[1,.5,.25]]*2,
            gain=[1,2],initial_K=[0,0],pads_K=[[0]*3]*2)
r = solve(**base)
assert list(map(F,r["half_width_K"])) == [F(1,2)]*2
assert F(r["witness"][0]["dark_K"]) == -1
r = solve(**dict(base,pads_K=[[.01]*3]*2))
assert list(map(F,r["half_width_K"])) == [F(".48"),F(".52")]
r = solve(**dict(base,histories_K=[[0,.5,.75],[0,0,0]],initial_K=[0,1]))
assert F(r["half_width_K"][1]) == 0
