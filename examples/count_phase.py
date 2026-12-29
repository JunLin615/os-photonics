"""Rounded synthetic means, not random draws or a detector calibration."""
import copy
import json
from os_photonics import solve

sample = {"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0,"receive":{"source":"synthetic","irradiance_W_m2":1000000,"reference_sqrt_W":[1e-8,2e-8],"phase_rad":[0,1.5707963267948966,3.141592653589793,4.71238898038469]}}}
receive = solve(sample)["result"]["collection"]["receive"]
assert receive["status"] == "computed"
energy = 6.62607015e-34*299792458/532e-9


def observe(seconds):
    frames = [dict(seconds=seconds, saturated=False, phase_rad=r["phase_rad"],
                   phase_error_rad=.001,
                   plus_e=round(seconds*(12+.7*r["plus_W"]/energy)),
                   minus_e=round(seconds*(15+.6*r["minus_W"]/energy)))
              for r in receive["frames"]]
    return dict(task="phasefit", stationary=True, source="synthetic two-site interference",
                cross_limit_W=3e-16, frames=frames,
                counting=dict(source="synthetic ideal counters", model="poisson",
                              alpha=.05, wavelength_nm=532, qe=[.7, .6]))


times = [.001, 1, 10]
results = [r["result"] for r in solve([observe(t) for t in times])]
for t, row in zip(times, results):
    for key, x in zip(("real_W", "imag_W"), receive["cross_W"]):
        assert row[key][0] <= x <= row[key][1]
    print(json.dumps(dict(seconds=t, phase_rad=row["phase_rad"], imag_W=row["imag_W"])))
assert results[0]["phase_rad"] is None
assert results[1]["imag_W"][0] < 0 < results[1]["imag_W"][1]
assert results[2]["imag_W"][0] > 0

# A crossed periodic structure has two coherent input orders.
panel = {"task":"crossed","wavelength_nm":560,"period_nm":875,"period_y_nm":903.2258064516129,"thickness_nm":80,"indices":[[[1.5,0.02],1],[1,1]],"azimuth_deg":44.09061955080086,"coherent":{"source":"synthetic","inputs":[{"m":0,"n":0,"jones":[[0,0],[1,0]],"amplitude_sqrt_W":[0.00001,0]},{"m":1,"n":1,"jones":[[0,0],[1,0]],"amplitude_sqrt_W":[0,0.00001]}]}}
trials = []
for re, im in ((1, 0), (0, 1), (-1, 0), (0, -1)):
    trial = copy.deepcopy(panel)
    trial["coherent"]["inputs"][1]["amplitude_sqrt_W"] = [re*1e-5, im*1e-5]
    trials.append(trial)
orders = [next(o for o in row["result"]["coherent"]["orders"]
               if o["m"] == o["n"] == 0 and o["side"] == "T") for row in solve(trials)]
powers = [o["power_W"] for o in orders]
assert 105e-12 < powers[1] < 106e-12
for i in (0, 1):
    assert abs((powers[i]+powers[i+2])/2 - orders[i]["incoherent_W"]) < 1e-22


# Separate predeclared budgets, with no data-dependent stopping.
import math
orders = solve({"task":"examples"})["fringes"]
for photons in (500,5000):
    for line in orders["channels"]:
        w = line["wavelength_nm"]
        line["counting"] = dict(wavelength_nm=w,qe=[.7,.6],alpha=.025,model="poisson",source="synthetic")
        line["cross_limit_W"] = .5*photons*6.62607015e-34*299792458/(w*1e-9)
        for frame in line["frames"]:
            t = frame["phase_rad"]
            contrast = .8*math.cos(4*math.pi*450/w-t)
            frame.clear()
            frame.update(phase_rad=t,phase_error_rad=0,seconds=1,saturated=False,
                         plus_e=round(.7*photons*(1+contrast)/2),
                         minus_e=round(.6*photons*(1-contrast)/2))
    out = solve(orders)["result"]
    bands = out["regions_nm"]
    assert len(bands) == (4 if photons==500 else 1)
    assert any(l<=450<=h for l,h in bands)
    assert out["counting_union_alpha"] == .05
    print(json.dumps(dict(photons=photons,bands_nm=bands,alpha=out["counting_union_alpha"])))


# Return to calibrated power readings for the wavelength-scale experiment.
static = solve({"task":"examples"})["fringes"]
ids = [c["id"] for c in static["channels"]]
def group(names):
    return dict(ids=names,source="synthetic calibration",range=[.999,1.001])

common,separate = [x["result"]["regions_nm"] for x in solve([
    dict(static,range_nm=[42000,45000],wavelength_scales=g)
    for g in ([group(ids)],[group([i]) for i in ids])])]
assert len(common)==1 and len(separate)==9
# At z=43340 nm use effective distances z/s of 43350 and 43330 nm,
# differing from 450 by 143 and 134 reflection periods respectively.
for w,d in [(600,43350),(640,43330)]:
    assert .999 < 43340/d < 1.001 and (d-450)%(w/2)==0
assert any(a<=43340<=b for a,b in separate) and common[0][0]>43606
print(json.dumps(dict(shared_nm=common,independent_groups=len(separate))))
