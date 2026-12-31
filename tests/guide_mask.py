"""Compare masked full Maxwell solves to a translated core and subdivided L guide."""
from os_photonics import hybrid_facet, hybrid_heat
from os_photonics.utilities import guide
import numpy as np

p = guide("hybrid_band")["example"]["parameters"]
p["wavelength_nm"] = 1550
layer = dict(guide=p["left"],k_core=.01,k_clad=.001,length_nm=300,shape=[2,2,2],nodes=10)
def run(section):
    trial = hybrid_facet.solve(**p,layers=[section])["fine"]
    s = np.array([[complex(*z) for z in row] for row in trial["S"]])
    assert np.max(abs(s-s.T))<1e-10
    heat = hybrid_heat.grid(trial,[[.002,0],[0,.003],[.001,0],[.002,.001]],index=0,heat_fraction=1)
    assert abs(heat["quadrature_delta_W"])<1e-15
    return s,heat

mask = [[True,False],[True,False]]
s,h = run(dict(layer,core_mask=mask))
ref,q = run(dict(layer,guide=dict(p["left"],core_nm=[125,250],center_nm=[-62.5,0])))
assert np.max(abs(ref-s))<1e-10
assert abs(q["region_W"]["core"]-h["region_W"]["core"])<1e-15
assert h["regions"]==["core","clad"]*4
elbow = dict(layer,core_mask=[[True,False],[True,True]],guide=dict(p["left"],angle_rad=.35))
a,ha = run(elbow)
b,hb = run(dict(elbow,shape=[4,4,2],core_mask=[[True]*2+[False]*2]*2+[[True]*4]*2))
assert np.max(abs(a-b))<1e-10 and np.max(abs(a-ref))>.01
assert abs(ha["region_W"]["core"]-hb["region_W"]["core"])<1e-15
values = [[3.48,.01],[1.44,.001],[3.48,.01],[3.48,.01]]
u,hu = run(dict(elbow,column_index=values))
assert np.max(abs(a-u))<1e-10
values[1] = [1.45,.005]
v,hv = run(dict(elbow,column_index=values))
assert np.max(abs(a-v))>1e-4 and hv["region_W"]["clad"]>hu["region_W"]["clad"]
print(np.max(abs(ref-s)),np.max(abs(a-b)),hv["region_W"],hv["quadrature_delta_W"])
for change in (dict(core_mask=[[True]]),dict(core_mask=[[1]*2]*2),dict(column_index=[[1,-1]]*4)):
    try:
        run(dict(layer,**change))
    except ValueError:
        continue
    raise AssertionError(change)
