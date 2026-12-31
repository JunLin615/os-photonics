"""Separate synthetic cladding photoelasticity inside a finite thermal window."""
from copy import deepcopy
import numpy as np
from os_photonics import hybrid_solid, hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
band["frequencies_Hz"] = ["194e12"]
case["receiver"]["lines"] = [dict(case["receiver"]["lines"][0],frequency_Hz="194e12")]
settings = case["settings"]
mechanics = settings["mechanics"]
layer = band["parameters"]["layers"][0]
layer.update(shape=[2,2,2],core_mask=[[True,False],[True,True]],nodes=8)
law = mechanics["laws"][0]
clad = dict(source="synthetic host",samples=[[w,(.25*np.eye(6)).tolist()] for w in [1540,1560]])

# One central hole plus four padding columns. Expand host in x to cover all.
model = deepcopy(band)
section = model["parameters"]["layers"][0]
section["padding"] = [1,0]
section["column_index"] = [[3.48,.01] if i in [1,5,6] else [1.44,0.] for i in range(8)]
body = deepcopy(mechanics["solid"])
points = np.asarray(body["nodes_m"]) * [2,1,1]
body["nodes_m"] = points.tolist()
strain = .01
motion = strain*points
result = dict(kind="solid",frame="bench",stress_Pa=[[0]*6]*6,displacement_m=motion.tolist(),
              deformed_m=(points+motion).tolist())
args = dict(band=model,solid=body,result=result,groups=mechanics["groups"],laws=[dict(law,clad=clad)],
            strain_kind="total",clip=True,tolerance_m=1e-18)
report = hybrid_solid.return_band(**args)
field = report["solid_projection"]["fields"][0]
np.testing.assert_allclose(field["clad_volume_m3"],[125**2*500e-27]*5,rtol=1e-12,atol=0)
np.testing.assert_allclose(field["clad_strain"],[np.eye(3)*strain]*5,atol=1e-15)
samples = report["samples"][0]["materials"]
assert [s["column"] for s in samples if s["field"]=="clad_photoelastic"] == [0,2,3,4,7]

# Uniform isotropic delta B in cladding is equivalent to a scalar index shift.
def S(report):
    return np.asarray(report["samples"][0]["S"])

without = hybrid_solid.return_band(**dict(args,laws=[law]))
assert report["mechanics"]["sections"] == without["mechanics"]["sections"]
difference = abs(S(report)-S(without)).max()
assert difference>1e-6
for i in [0,2,3,4,7]:
    section["column_index"][i] = [(1/1.44**2+.25*strain)**-.5,0.]
scalar = hybrid_solid.return_band(**dict(args,laws=[law]))
delta = abs(S(report)-S(scalar)).max()
assert delta<1e-10
print(difference,delta)
with np.testing.assert_raises_regex(ValueError,"incomplete"):
    hybrid_solid.project(**dict(args,band=dict(model,parameters=dict(model["parameters"],
        layers=[dict(section,padding=[2,0])]))))

# Clamped heat exchange on the original host and L profile.
law.update(clad=clad)
settings.update(transverse=True)
settings["materials"][0]["clad"] = dict(settings["materials"][0],dn_dK=-.001,dk_dK=0.)
mechanics.update(clip=True)
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
case["physics_source"]="os-physics 07801e7"
run = hybrid_loop.solve(**case)
assert run["status"]=="converged",run["status"]
assert len(run["returned"]["report"]["solid_projection"]["fields"][0]["clad_strain"])==1
last = run["history"][-1]
assert abs(last["heat_W"]-last["environment_W"])<1e-14
print(last)
