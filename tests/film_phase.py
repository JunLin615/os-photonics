"""Independent recursive-film checks of characteristic-matrix mixed derivatives."""
from copy import deepcopy
import math
from os_photonics import film_phase, solve

sell = dict(source="synthetic",model="sellmeier",valid_nm=[450,800],terms=[[1.2,12000]])
loss = dict(source="synthetic",model="lorentz",valid_nm=[450,800],terms=[[1,180,.03]])
table = dict(source="synthetic",samples=[[500,1.7,.02],[650,1.6,.03]])
jobs = []
for pol in "sp":
    layers = [dict(n=n,thickness_nm=d) for n,d in [(sell,83),(loss,141),(table,60)]]
    case = dict(wavelength_nm=600,polarization=pol,angle_deg=43,substrate_n=1.52,layers=layers)
    result = film_phase.solve(**case)
    jobs.append((case,result))
    for i in range(len(layers)):
        for sign in (-1,1):
            moved = deepcopy(case)
            moved["layers"][i]["thickness_nm"] += sign*.001
            jobs.append((moved,None))
refs = [out["result"] for out in solve([dict(task="delay",method="local",**job) for job,_ in jobs])]
errors = []
for j,(_,result) in enumerate(jobs):
    if not result:
        continue
    for port in "rt":
        for key in ("gd_fs","gdd_fs2"):
            assert abs(result[port][key]-refs[j][port][key])<1e-12
            for i,g in enumerate(result["layer_gradients"]):
                low, high = refs[j+1+2*i:j+3+2*i]
                diff = (high[port][key]-low[port][key])/.002
                errors.append(abs(diff-g[port][key+"_per_nm"]))
assert max(errors)<1e-8
print(max(errors))

def stack(indices):
    return dict(wavelength_nm=600,substrate_n=1,polarization="s",
                layers=[dict(n=n,thickness_nm=150/n) for n in indices])

air = film_phase.solve(**stack([1]))
assert air["r"]["status"]=="undefined_phase"
assert air["layer_gradients"][0]["r"]["gdd_fs2_per_nm"] is None
assert abs(air["layer_gradients"][0]["t"]["gd_fs_per_nm"]-1/299.792458)<1e-14
ar = film_phase.solve(**dict(stack([math.sqrt(1.5)]),substrate_n=1.5))
assert ar["R"]<1e-28 and ar["r"]["status"]=="undefined_phase"
split = film_phase.solve(**stack([1+math.sqrt(2)]))
assert abs(split["R"]-.5)<1e-14
mirror = [2.2,1.45]*6
assert film_phase.solve(**stack(mirror))["R"]>.97
cavity = stack(mirror+[1.45,1.45]+mirror[::-1])
cavity["wavelength_nm"] = 600.5
r = film_phase.solve(**cavity)
ref = solve(dict(cavity,task="delay",method="local"))["result"]
assert abs(r["t"]["gdd_fs2"]-ref["t"]["gdd_fs2"])<1e-7
print(r["T"],r["t"]["gd_fs"],r["t"]["gdd_fs2"])
