"""Receiver-weighted redesign. All coatings, targets and spectra are synthetic."""
import json
from os_photonics import solve
from recipe_challenge import detector_curves
from robust_dichroic import candidate


def interpolate(curve, w):
    rows = curve["rows"]
    for (a, x), (b, y) in zip(rows, rows[1:]):
        if a <= w <= b:
            return x+(y-x)*(w-a)/(b-a)
    raise ValueError(w)


receiver = detector_curves()
pump, signal = [], []
for p in ("s", "p"):
    for a in (40, 45, 50):
        pump.append(dict(polarization=p, angle_deg=a, wavelength_nm=532, weight=1))
    for w in range(555, 900, 10):
        weight = w*interpolate(receiver["power_W_nm"], w)*interpolate(receiver["quantum_efficiency"], w)
        signal.append(dict(polarization=p, angle_deg=45, wavelength_nm=w, weight=weight))

start = candidate(490)["stack"]
start["layers"] *= 2
request = dict(task="refine", source="synthetic D490 doubled", stack=start,
               quantum_nm=0.25, max_evaluations=160, allowed_materials=["H", "L"],
               scenarios=[dict(id="thin", relative=-0.01), dict(id="thick", relative=0.01)],
               targets=[dict(id="leak", quantity="T", direction="min", weight=2,
                             limit=0.15, reduction="worst", samples=pump),
                        dict(id="counts", quantity="T", direction="max", weight=1,
                             limit=0.70, reduction="mean", samples=signal)])
fit = solve(request)["result"]
design = fit["quantized"]
assert not fit["initial"]["meets_limits"] and design["training"]["meets_limits"]
stack = design["stack"]
print(json.dumps(dict(status=fit["status"], ticks=design["ticks"],
                      thickness_nm=sum(l["thickness_nm"] for l in stack["layers"]),
                      start=fit["initial"]["binding"], final=design["training"]["binding"])))

# Recheck rounded layers with interval enclosures instead of training nodes.
for p in ("s", "p"):
    test = solve(dict(task="anglebound", stack=stack, wavelength_nm=532, polarization=p,
                      range_deg=[40, 50], scale_range=[0.99, 1.01], limit=0.15,
                      max_depth=20, max_intervals=4096))["result"]
    assert test["status"] == "bounded"
    print(json.dumps(dict(polarization=p, peak=test["peak"],
                          upper=max(i["max"] for i in test["intervals"]))))
for scale in (0.99, 1, 1.01):
    device = dict(stack, layers=[dict(l, thickness_nm=scale*l["thickness_nm"]) for l in stack["layers"]])
    data = [v["result"] for v in solve([
        dict(task="bandbound", stack=device, polarization=p, range_nm=[550, 900], angle_deg=45,
             receiver=receiver, max_intervals=2048) for p in ("s", "p")])]
    assert all(d["status"] == "bounded" for d in data)
    base = sum(d["unfiltered_e_s"] for d in data)
    fraction = [sum(d["transmitted_e_s"][j] for d in data)/base for j in (0, 1)]
    assert fraction[0] > 0.70
    print(json.dumps(dict(scale=scale, detected_fraction=fraction)))

# Keep the thick condition. A rear treatment changes the physical device.
for rear in ([], [dict(n=1.25, thickness_nm=145)]):
    plate = dict(device, substrate_thickness_nm=1e6, coherence=0, back_layers=rear)
    data = [v["result"] for v in solve([
        dict(task="bandbound", stack=plate, polarization=p, range_nm=[550, 900], angle_deg=45,
             receiver=receiver, max_intervals=1024) for p in ("s", "p")])]
    assert all(d["status"] == "bounded" for d in data)
    bounds = [sum(d["mean_T"][j] for d in data)/2 for j in (0, 1)]
    if not rear:
        bare_upper = bounds[1]
        assert bounds[0] > 0.70
    else:
        assert bounds[0] > bare_upper
    print(json.dumps(dict(thick_plate_rear=rear, detected_fraction=bounds)))

    for p in ("s", "p"):
        pump_case = dict(stack, substrate_thickness_nm=1e6, coherence=0, back_layers=rear)
        result = solve(dict(task="anglebound", stack=pump_case, wavelength_nm=532, polarization=p,
                            range_deg=[40, 50], scale_range=[0.99, 1.01], limit=0.15,
                            max_depth=20, max_intervals=4096))["result"]
        assert result["status"] == "bounded"
        print(json.dumps(dict(rear=rear, polarization=p, plate_peak=result["peak"])))
