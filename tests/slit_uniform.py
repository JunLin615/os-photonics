"""Check pole parity and fitted parameter constraints with synthetic data."""
from os_photonics.slit_uniform import predict,search
from os_photonics.utilities import guide
import numpy as np

study = guide("slit_counter")["example"]["slit"]["receiver"]["study"]
args = 532,142.08,1.5+.01j,12
p = predict(*args,[[0],[180]],[0,0],[1])
# Opposite commands at complementary angles give opposite S1 differences.
y = predict(*args,[[0],[180]],[1j,-1j],[1])
assert max(abs(y-[p[0]+1j*p[1],p[1]-1j*p[0]]))<1e-13
try:
    predict(*args,[[0,90]],[0],[1,-1])
except ValueError:
    pass
else:
    raise AssertionError("accepted zero throughput")
angles = [[r["angle_deg"]] for r in study["readings"]]
z = [complex(*r["counter"]) for r in study["readings"]]
data = predict(*args,angles,z,[1])*(1+.0002j)
out = search(study=study,observed=data,ratios=z,nodes=[0],weights=[1])
candidate = out["candidate"]
assert abs(candidate["gain"]-1)<=.001 and abs(candidate["index"]-args[2])<=study["index_radius"]
assert abs(candidate["radius_nm"]-142.08)<=.02 and abs(candidate["offset_deg"])<=.1
assert max(out["residual"])<1e-5

# At the forward pole S2 = S1, at the backward pole S2 = -S1.
y = predict(*args,[[0],[180]],[1j,-1j],[[1],[2]],channel="S2",normalize=False)
assert max(abs(y-[p[0]+1j*p[1],-2*(p[1]-1j*p[0])]))<1e-13
null = predict(*args,[[30,30],[90,90]],[.5,.3j],[1,-1],normalize=False)
assert max(abs(null))<1e-13
