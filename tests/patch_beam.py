"""Synthetic finite illumination, discrete dipole limit and OS Physics readback."""
import json
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import patch_beam as beam


case = beam.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_beam"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="within_tolerance"
for row in out["results"]:
    fine = row["fine"]
    states = fine["states"]
    total = states["total"]
    for k,v in total.items():
        close(v,sum(np.array(states[s][k]) for s in ("background","induced","interference")),
              rtol=1e-11,atol=1e-28)
    assert states["interference"]["support_W"]<0
    close(total["support_W"],total["halfspace_W"]+sum(total["layer_W"]))
    close(total["support_W"],np.sum(total["window_W"])+total["outside_xy_W"]+total["tail_W"])
    close(fine["source_W"],total["vacuum_W"]+total["support_W"]+sum(fine["part_W"]),rtol=1e-7)
    print("support, interference, balance W",total["support_W"],
          states["interference"]["support_W"],fine["balance_W"])
close(out["window_W"],sum(np.array(x["fine"]["states"]["total"]["window_W"]) for x in out["results"]))

# Vertical electric dipole at distance 2.5 pitches from a single uniform
# absorbing medium. No patch. Integrate upward TM radiation independently in
# polar cosine and azimuth, with the discrete admittance and staggered phase.
eps = 2.25+.25j
line = dict(wavelength_nm=600,indices=[1,1],support=[dict(epsilon_r=[2.25,.25])],
            drives=[dict(ijk=[0,0,-3],axis="z",P_over_eps0_V_m=[1e6,0])])
blank = beam.solve(**dict(case,lines=[line]))["results"][0]["fine"]
assert sum(blank["part_W"])==blank["states"]["interference"]["support_W"]==0
t = 2*np.pi*40/600
u,w = np.polynomial.legendre.leggauss(64)
mu = (u+1)/2
rho = t*np.sqrt(1-mu**2)
p = mu*t
q = 2*np.arcsin(p/2)
b = np.sqrt(eps*t*t-rho*rho)
y = np.cos(q/2)/p
yb = eps*np.sqrt(1-b*b/4)/b
r = (y-yb)/(y+yb)
phi = np.arange(80)*np.pi/40
jac = (1-(np.outer(rho,np.cos(phi))/2)**2)**-.5*(1-(np.outer(rho,np.sin(phi))/2)**2)**-.5
weight = jac.mean(axis=1)*(1-mu*mu)/np.cos(q/2)
up = (40e-9*1e6)**2/(2*376.730313668)*t**4/(8*np.pi)*np.dot(w/2,weight*abs(1-r*np.exp(5j*q))**2)
close(blank["states"]["total"]["vacuum_W"],up,rtol=1e-7)
print("uniform upward W",up,blank["states"]["total"]["vacuum_W"])

# Splitting that same medium cannot change the absorbed power or local heat.
split = dict(line,support=[dict(line["support"][0],cells=1),*line["support"]])
other = beam.solve(**dict(case,lines=[split],depth=1))["results"][0]["fine"]
for k in ("window_W","support_W","tail_W"):
    close(other["states"]["total"][k],blank["states"]["total"][k],rtol=1e-9)
for bad in (dict(boxes=[case["boxes"][0]]*2), dict(first=[11,3]),
            dict(lines=[dict(line,indices=[1,[1,-.01]])])):
    with np.testing.assert_raises(ValueError):
        beam.solve(**dict(case,**bad))

hot = beam.hot_example()
result = beam.steady(**hot)
assert result["status"]=="converged"
history = result["history"]
print(history)
assert history[0]["proposal_K"][0]>history[0]["proposal_K"][1]>300
opt = result["optical"]
for i,temp in enumerate(result["used_K"]):
    close(opt["boxes"][i]["low_nm"][2],-34*(1+1e-4*(temp-300)),rtol=1e-13)
    close(opt["lines"][1]["indices"][i][0],1.54+.001*(temp-300),rtol=1e-13)
# Independent six-neighbour balance, fixed-temperature bottom half-cell.
T = np.array(result["thermal"]["temperature_K"]).reshape(4,3,4)
flux = np.zeros_like(T)
for axis in range(3):
    for side in (-1,1):
        neighbour = np.take(T,np.clip(np.arange(T.shape[axis])+side,0,T.shape[axis]-1),axis=axis)
        flux += (T-neighbour)*40e-9
flux[-1] += 2*(T[-1]-300)*40e-9
power = np.zeros_like(T)
power[1:] = opt["window_W"]
power[0,1,1:3] = opt["part_W"]
close(flux,power,atol=1e-18)
close(power.sum(),history[-1]["mapped_W"])
close(history[0]["mapped_W"]+history[0]["omitted_W"],sum(out["part_W"])+
      sum(x["fine"]["states"]["total"]["support_W"] for x in out["results"]))
assert beam.steady(**dict(hot,max_omitted_W=1e-9))["status"]=="outside_window_budget"
coarse = beam.steady(**dict(hot,case=dict(case,nodes=12)))
print("12 to 24",coarse["status"],[x["max_change"] for x in coarse["optical"]["results"]])
assert coarse["status"]=="unresolved_optical"
