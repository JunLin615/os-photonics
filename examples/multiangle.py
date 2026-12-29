"""A frozen 36-layer transfer check and a new local search from D490."""
import json
from os_photonics import solve
from detector_redesign import make_request, detector_curves


request = make_request()
template = request["stack"]["layers"][:2]
request["stack"]["layers"] = template*18
signal = request["targets"].pop()
for angle in (40, 45, 50):
    request["targets"].append(dict(signal, id=f"signal-{angle}",
                                   samples=[dict(s, angle_deg=angle) for s in signal["samples"]]))
request.update(memory=8, max_evaluations=145, source="synthetic 18 pairs")
fit = solve(request)["result"]
candidate = fit["quantized"]
print(json.dumps(dict(search=fit["status"], starting=fit["initial"]["binding"],
                      local=candidate["training"]["binding"], ticks=candidate["ticks"])))
assert candidate["training"]["binding"]["score"] > fit["initial"]["binding"]["score"]

# Freeze one search result so floating-point changes of the optimization
# path cannot silently change the optical device under comparison.
ticks = [203,262,251,431,275,360,206,383,278,393,241,369,244,386,260,380,244,378,254,385,256,380,243,376,253,390,261,377,222,374,263,399,216,318,203,375]
layers = [dict(template[i % 2], thickness_nm=t*0.25) for i, t in enumerate(ticks)]
assert all(50 <= v["thickness_nm"]*scale <= 110 for v in layers for scale in (0.99, 1.01))
for treated in (False, True):
    rear = [dict(n=1.25, thickness_nm=145)] if treated else []
    plate = dict(substrate_n=1.52, layers=layers, substrate_thickness_nm=1e6,
                 coherence=0, back_layers=rear)
    for pol in ("s", "p"):
        result = solve(dict(task="anglebound", stack=plate, wavelength_nm=532, polarization=pol,
                            range_deg=[40, 50], scale_range=[0.99, 1.01], limit=0.15,
                            max_depth=24, max_intervals=4096))["result"]
        assert result["status"] == "bounded"
    # The rear is independent of the front fabrication run here.
    for angle in ([40, 42.5, 47.5] if treated else [40]):
        thick = dict(plate, layers=[dict(l, thickness_nm=l["thickness_nm"]*1.01) for l in layers])
        rows = [r["result"] for r in solve([
            dict(task="bandbound", stack=thick, polarization=p, angle_deg=angle,
                 range_nm=[550, 900], receiver=detector_curves(), max_intervals=2048)
            for p in ("s", "p")])]
        assert all(v["status"] == "bounded" for v in rows)
        bounds = [sum(v["mean_T"][j] for v in rows)/2 for j in (0, 1)]
        print(json.dumps(dict(treated=treated, angle_deg=angle, relative_signal=bounds)))
        if angle == 40:
            assert bounds[0] > 0.70 if treated else bounds[1] < 0.70
