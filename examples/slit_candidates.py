"""Paired-rate CSV to candidate discrimination with a held-out angle-free band."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import math
from os_photonics import solve
from os_photonics.slits import read_slits


def airy(d, center, radius, bins):
    # Integrate the tent kernel at normal incidence, n0=ns=1, n=2.
    acc = 0.
    for j in range(2*bins):
        u = (j+.5)/bins-1
        phase = 4*math.pi*d/(center+radius*u)
        acc += (1-abs(u))/(1+.5625*math.sin(phase)**2)
    return acc/bins


bands = [("narrow", 600, 1), ("wide", 600, 60), ("blind", 550, 2)]
with TemporaryDirectory() as directory:
    rates = Path(directory)/"rates.csv"
    profiles = Path(directory)/"profiles.csv"
    data = ["id,angle_deg,polarization,saturated,sample_e_s,sample_bound_e_s,"
            "reference_e_s,reference_bound_e_s,dark_e_s,dark_bound_e_s"]
    shapes = ["id,wavelength,relative_weight"]
    for label, wave, half in bands:
        truth = airy(150, wave, half, 1024)
        assert abs(truth-airy(150, wave, half, 512)) < 1e-6
        data.append(f"{label},0,s,false,{100+1e6*truth},100,1000100,0,100,0")
    for label, wave, half in bands+[("target", 550, 2)]:
        shapes.extend([f"{label},{wave-half},0", f"{label},{wave},1", f"{label},{wave+half},0"])
    rates.write_text("\n".join(data), encoding="utf8")
    profiles.write_text("\n".join(shapes), encoding="utf8")
    request = read_slits(rates, profiles, source="synthetic Airy", kind="synthetic", matched=True,
                         wavelength_unit="nm", specimen="air film", instrument="tent")

# Keep the blind reading outside both the fit and the passive target bound.
narrow, wide, blind = request["readings"]
training = dict(request, readings=[narrow, wide])
constraints = solve(training)["result"]
assert constraints["status"] == "outer_only"
jobs = []
for d in (150, 300):
    for row in request["readings"]:
        shape = row["response"]
        jobs.append(dict(task="bandbound", stack=dict(substrate_n=1,
                         layers=[dict(n=2, thickness_nm=d)]), method="affine",
                         range_nm=[shape["rows"][0][0], shape["rows"][-1][0]],
                         angle_deg=0, polarization="s", response_weight=shape,
                         tolerance=1e-6, max_intervals=128))
predictions = [r["result"]["mean_T"] for r in solve(jobs)]


def supported(effective):
    return [all(abs(r["T"]-min(max(r["T"], lo), hi)) <= r["abs_error_T"]
                for r, (lo, hi) in zip(effective, predictions[i:i+2])) for i in (0, 3)]


nominal = constraints["calibration"]["effective"]
assert supported(nominal[:1]) == [True, True]
assert supported(nominal) == [True, False]
uncertain = dict(wide, response=dict(wide["response"], calibration=dict(
    source="synthetic shape budget", tv=.03)))
loose = solve(dict(training, readings=[narrow, uncertain]))["result"]["calibration"]["effective"]
assert supported(loose) == [True, True]
assert predictions[2][0] <= blind["T"] <= predictions[2][1]
assert predictions[5][1] < blind["T"]-blind["abs_error_T"]
print(json.dumps(dict(profiles=bands, T_150=predictions[:3], T_300=predictions[3:],
                      heldout_T=blind["T"], passive_without_model=constraints["mean_T"])))

# Only the first two rows enter this inverse problem. Wavelength and
# deposited thickness scales are separate unknowns with a common ratio.
cover = dict(source="synthetic process and wavelength limits",
             stack=dict(substrate_n=1, layers=[dict(n=2, thickness_nm=150)]),
             thickness_scale=[.95, 2.05], wavelength_scale=[.99, 1.01],
             cells=128, max_intervals=32)
results = solve([dict(training, readings=rows, scale_cover=cover)
                 for rows in ([narrow], [narrow, wide], [narrow, uncertain])])
regions = [r["result"]["cover"]["regions"] for r in results]
assert [len(r) for r in regions] == [2, 1, 2]
for s in (.99, 1., 1.01):
    for name in ("thickness_scale", "wavelength_scale"):
        lo, hi = regions[1][0][name]
        assert lo <= s <= hi
print(json.dumps(dict(narrow=regions[0], both=regions[1], uncertain=regions[2])))


# In this separate trial a process witness confines the scale to [.98,1.03].
# The independent receiver has its own absolute wavelength axis.
cases = []
for axis, radius in (("indicated", .01), ("absolute", .01), ("absolute", .0001)):
    trial = dict(cover, thickness_scale=[.98, 1.03], cells=48,
                 wavelength_scale=[1-radius, 1+radius],
                 probe=dict(blind["response"], axis=axis))
    cases.append(dict(training, scale_cover=trial))
outputs = solve(cases)
predicted = [item["result"]["cover"]["regions"][0]["probe_T"] for item in outputs]
indicated, absolute, calibrated = predicted
assert all(lo <= blind["T"] <= hi for lo, hi in predicted)
# D=W=1.01 changes no training reading, but moves the absolute probe.
alternate = airy(151.5, 550, 2, 1024)
assert absolute[0] <= alternate < min(indicated[0], calibrated[0])
print(json.dumps(dict(same_axis=indicated, absolute=absolute, calibrated=calibrated,
                      alternate_absolute=alternate)))


# Separate synthetic absorption edge. Multiple-reflection geometric series
# in air, evaluated directly on the physical wavelength axis.
def edge_power(D, W, center, bins):
    import cmath
    total = 0.
    for j in range(2*bins):
        u = (j+.5)/bins-1
        wavelength = (center+4*u)*W
        k = .01+.11*min(1.,max(0.,(wavelength-595)/10))
        n = complex(2,k)
        p = cmath.exp(2j*math.pi*n*150*D/wavelength)
        r = (n-1)/(n+1)
        t = (1-r*r)*p/(1-r*r*p*p)
        total += (1-abs(u))*abs(t)**2
    return total/bins


def tent(x):
    return dict(source="synthetic tent", rows=[[x-4,0],[x,1],[x+4,0]])


edge = dict(source="synthetic absorption edge",
            samples=[[500,2,.01],[595,2,.01],[605,2,.12],[700,2,.12]])
trial = dict(source=edge["source"], thickness_scale=[.99,1.01], wavelength_scale=[.99,1.01],
             stack=dict(substrate_n=1,layers=[dict(n=edge,thickness_nm=150)]),
             cells=4,wavelength_cells=16,max_intervals=24,probe=dict(tent(550),axis="absolute"))
scale = 1.0054
signal = edge_power(scale,scale,600,2048)
assert abs(signal-edge_power(scale,scale,600,1024)) < 1e-7
fit = solve(dict(task="slitbound",kind="synthetic",specimen="edge",instrument="ideal",
                 source=edge["source"],angle_deg=0,polarization="s",target=tent(550),
                 readings=[dict(id="edge",T=signal,abs_error_T=.0001,response=tent(600))],
                 scale_cover=trial))["result"]["cover"]
held = edge_power(scale,1,550,2048)
assert all(row["wavelength_scale"][0]>1 for row in fit["regions"])
assert any(all(row[key][0] <= scale <= row[key][1] for key in ("thickness_scale","wavelength_scale"))
           and row["probe_T"][0] <= held <= row["probe_T"][1] for row in fit["regions"])
print(json.dumps(dict(edge_T=signal,equal_ratio_T=edge_power(1,1,600,2048),
                      retained=len(fit["regions"]),excluded=len(fit["excluded"]),absolute_T=held)))
