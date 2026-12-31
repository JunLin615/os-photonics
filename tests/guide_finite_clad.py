"""Two synthetic finite hosts, moving joints and per-cell conductivities."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(save_traces=True,frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=8,shape=[2,2,1],core_mask=[[True,False],[True,True]],length_nm=200)
band["parameters"]["layers"].append(dict(layer,length_nm=300))
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
mech["solid"]["materials"][0]["alpha_per_K"] = .001
mech["solid"]["fixed"] = list(range(12))
mech.update(relief_snap_nm=.5,groups=[list(range(6))]*2,relief_sweep=True,strain_kind="total")
mech["laws"] = [dict(mech["laws"][0],clad=dict(source=f"host {i}",
    samples=[[w,(p*np.eye(6)).tolist()] for w in [1540,1560]])) for i,p in enumerate([.25,-.1])]
settings.update(transverse=True)
settings["materials"] = [dict(settings["materials"][0],clad=dict(settings["materials"][0],dn_dK=p,dk_dK=0.))
                         for p in [-.001,.002]]
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
case["physics_source"] = "os-physics a403e35"
band["parameters"]["layers"][1]["core_mask"] = [[False,True],[True,True]]
settings.update(finite_clad=[[1.54,.003],[1.61,.005]],section_k_W_mK=[[2,4],[3,5]])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
temps = out["returned"]["column_K"]
report = out["returned"]["report"]
profile = report["relief"]
layers = report["tables"][0]["parameters"]["layers"]
for slab,hosts,cores in zip(layers,profile["clad_sections"],profile["column_sections"]):
    assert slab["guide"]["n_clad"]==1.44
    for j,(owner,core) in enumerate(zip(hosts,cores)):
        if core>=0:
            continue
        n,k = slab["column_index"][j]
        if owner<0:
            assert [n,k]==[1.44,0]
        else:
            n0,loss = settings["finite_clad"][owner]
            assert k==loss and abs(n-n0-[-.001,.002][owner]*(temps[owner][j]-300))<1e-12
mix = out["mapping"]["thermal_mix"]
f = np.array(mix["section_fractions"])
np.testing.assert_allclose(f.sum(axis=(0,1))+mix["background_fraction"],1)
np.testing.assert_allclose(f[:,0].sum(axis=0),out["mapping"]["core_fraction"],atol=1e-13)
assert abs(out["history"][-1]["heat_W"]-out["history"][-1]["environment_W"])<1e-14
print(temps,mix["k_W_mK"])

# Independent bench-cell projection at zero motion. Every column footprint
# is 125 x 125 nm within its own 150 x 150 nm thermal cell.
from os_photonics import hybrid_band, hybrid_heat, hybrid_solid
from os_physics import solve as physics
cold = hybrid_band.solve(**band)
mapping = hybrid_heat.assemble(report=cold,target=settings["target"],heat_fraction=.5,
                               keep_weights=True,column_weights=True,**drive)
fixed = hybrid_heat.conductivities(mapping,None,1,settings["section_k_W_mK"])
z = np.array([[130,70,0,0],[0,60,130,110]])/130
delta = np.array([[1,3,1,1],[4,2,2,2]])
expected = 1+(125/150)**2*(z.T @ delta)
np.testing.assert_allclose(fixed["k_W_mK"],expected.ravel(),rtol=1e-13)
# Recompute the final physical grid using a different mixture expression.
k = 1+f[0,0]+3*f[0,1]+2*f[1,0]+4*f[1,1]
grid = dict(out["mapping"]["grid"],faces=settings["thermal"]["faces"],k_W_mK=k.tolist())
np.testing.assert_allclose(physics(dict(kind="thermal",grid=grid))["temperature_K"],
                           out["thermal"]["temperature_K"],atol=1e-11,rtol=0)
solid = mech["solid"]
xyz = np.array(solid["nodes_m"])
motion = np.zeros_like(xyz)
motion[:,2] = .04*xyz[:,0]
result = dict(kind="solid",frame="bench",displacement_m=motion.tolist(),
              deformed_m=(xyz+motion).tolist())
request = dict(layers=band["parameters"]["layers"],solid=solid,result=result,tolerance_m=1e-16,
               snap_nm=.1,sweep=True,finite_clad=settings["finite_clad"])
swept = hybrid_solid.relief_stack(**request)
for slab,hosts,cores in zip(swept["layers"],swept["clad_sections"],swept["column_sections"]):
    for pair,owner,core in zip(slab["column_index"],hosts,cores):
        if core<0:
            assert pair==(settings["finite_clad"][owner] if owner>=0 else [1.44,0])
with np.testing.assert_raises_regex(ValueError,"identical guide lattice"):
    second = band["parameters"]["layers"][1]
    hybrid_solid.relief_stack(**dict(request,layers=[layer,dict(second,guide=dict(second["guide"],n_clad=1.6))]))
