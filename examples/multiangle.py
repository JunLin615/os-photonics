"""A frozen 36-layer transfer check and a new local search from D490."""
import json
from math import sin, sqrt, radians, erfc, log
from os_photonics import session
from detector_redesign import make_request, detector_curves, interpolate


# Reuse the installed JSONL worker for the following sequential cases.
# Close explicitly so a nonzero worker exit fails this script. The exit
# hook also releases it on an earlier assertion or exception.
import atexit
from contextlib import ExitStack
_worker_scope = ExitStack()
atexit.register(_worker_scope.close)
run_case = _worker_scope.enter_context(session())

request = make_request()
template = request["stack"]["layers"][:2]
request["stack"]["layers"] = template*18
signal = request["targets"].pop()
for angle in (40, 45, 50):
    request["targets"].append(dict(signal, id=f"signal-{angle}",
                                   samples=[dict(s, angle_deg=angle) for s in signal["samples"]]))
request.update(memory=8, max_evaluations=145, source="synthetic 18 pairs")
fit = run_case(request)["result"]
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
        result = run_case(dict(task="anglebound", stack=plate, wavelength_nm=532, polarization=pol,
                            range_deg=[40, 50], scale_range=[0.99, 1.01], limit=0.15,
                            max_depth=24, max_intervals=4096))["result"]
        assert result["status"] == "bounded"
    # The rear is independent of the front fabrication run here.
    for angle in ([40, 42.5, 47.5] if treated else [40]):
        thick = dict(plate, layers=[dict(l, thickness_nm=l["thickness_nm"]*1.01) for l in layers])
        rows = [r["result"] for r in run_case([
            dict(task="bandbound", stack=thick, polarization=p, angle_deg=angle,
                 range_nm=[550, 900], receiver=detector_curves(), max_intervals=2048)
            for p in ("s", "p")])]
        assert all(v["status"] == "bounded" for v in rows)
        bounds = [sum(v["mean_T"][j] for v in rows)/2 for j in (0, 1)]
        print(json.dumps(dict(treated=treated, angle_deg=angle, relative_signal=bounds)))
        if angle == 40:
            assert bounds[0] > 0.70 if treated else bounds[1] < 0.70

# A narrow pump invalidates a blanket incoherent-return assumption.
thin = [dict(l, thickness_nm=l["thickness_nm"]*0.99) for l in layers]
edge = dict(layers=thin, angle_deg=50, polarization="p", substrate_n=1.52,
            substrate_thickness_nm=1e6)
for width in (0.005, 0.1):
    spectrum = dict(source="synthetic", shape="gaussian", center_THz=299792.458/532,
                    fwhm_THz=width)
    fringe = run_case(dict(task="etalon", stack=edge, spectrum=spectrum, samples=128))["result"]["rows"][0]
    assert fringe["changes"]["T"] < 1e-8
    assert (fringe["T"] > 0.15) == (width == 0.005)
    print(json.dumps(dict(fwhm_THz=width, bare_leak=fringe["T"],
                          frozen_error=fringe["difference_T"], warnings=fringe["warnings"])))

# Geometric mean admittance at the exit for p. For a layer of index n,
# Yp² = n⁴/(n²-s²). Select the larger real root, then a quarter wave.
s = sin(radians(50))
product = 1.52**2/sqrt(1.52**2-s**2)/sqrt(1-s**2)
n = sqrt((product+sqrt(product**2-4*product*s*s))/2)
matched = [dict(n=n, thickness_nm=532/(4*sqrt(n*n-s*s)))]
# Truncate only the bound, not the assumed spectrum. Pessimistically
# transmit every photon outside the enclosed wavelength interval.
left, right = 531.99, 532.01
frequency = 299792.458/532
sigma = 0.005/sqrt(8*log(2))
tail = (erfc((frequency-299792.458/right)/(sqrt(2)*sigma)) +
        erfc((299792.458/left-frequency)/(sqrt(2)*sigma)))/2
assert 0 < tail < 1e-6
for p in ("s", "p"):
    model = dict(task="anglebound", stack=dict(layers=layers, substrate_n=1.52,
                 substrate_thickness_nm=1e6, back_layers=matched, coherence=1),
                 polarization=p, range_deg=[40, 50], scale_range=[0.99, 1.01],
                 wavelength_nm=532, wavelength_range_nm=[left, right], limit=0.148, max_depth=24, max_intervals=4096)
    r = run_case(model)["result"]
    assert r["status"] == "bounded"
    upper = max(i["max"] for i in r["intervals"])*(1-tail)+tail
    assert upper < 0.15
    print(json.dumps(dict(matched=matched, polarization=p, tail=tail, gaussian_upper=upper)))

# This separate signal check uses the thick front, nominal matched
# back and the same incoherent return assumption as the initial study.
thick_matched = dict(layers=[dict(l, thickness_nm=l["thickness_nm"]*1.01) for l in layers],
                     substrate_n=1.52, substrate_thickness_nm=1e6, coherence=0, back_layers=matched)
signals = [r["result"] for r in run_case([
    dict(task="bandbound", stack=thick_matched, angle_deg=40, polarization=p,
         range_nm=[550, 900], receiver=detector_curves(), max_intervals=4096, tolerance=0.008)
    for p in ("s", "p")])]
assert all(r["status"] == "bounded" for r in signals)
limits = [sum(r["mean_T"][j] for r in signals)/2 for j in (0, 1)]
assert limits[0] > 0.70
print(json.dumps(dict(matched_signal_40_deg=limits)))

# A common scale does not cover independently signed additive layer errors.
# Repeat the p-polarized pump check on precisely the same plate.
assert model["polarization"] == "p"
for radius, expected in ((.001, "bounded"), (.005, "bounded"), (.05, "violation")):
    case = dict(model, layer_radius_nm=[radius]*len(layers)+[0])
    out = run_case(case)["result"]
    print(json.dumps(dict(layer_radius_nm=radius, pump_status=out["status"],
                          peak=out["peak"], unresolved=out["unresolved"])))
    assert out["status"] == expected
    if expected == "bounded":
        assert max(row["max"] for row in out["intervals"])*(1-tail)+tail < .15
    elif expected == "violation":
        peak = out["peak"]
        scale = peak["scale"]
        offsets = peak["delta_nm"]
        shifted = [dict(l, thickness_nm=l["thickness_nm"]*scale+offsets[i])
                   for i, l in enumerate(layers)]
        assert all(50 <= l["thickness_nm"] <= 110 for l in shifted)
        rear = [dict(l, thickness_nm=l["thickness_nm"]*scale) for l in matched]
        plate = dict(layers=shifted, back_layers=rear, angle_deg=peak["angle_deg"],
                     substrate_n=1.52, substrate_thickness_nm=1e6, polarization="p")
        direct = run_case(dict(plate, task="backside", wavelength_nm=532, coherence=1))["result"]
        assert abs(direct["T"]-peak["value"]) < 1e-10
        pump = dict(source="synthetic", shape="gaussian", center_THz=frequency, fwhm_THz=.005)
        row = run_case(dict(task="etalon", stack=plate, spectrum=pump, samples=128))["result"]["rows"][0]
        assert row["changes"]["T"] < 1e-8 and row["T"] > .15
        print(json.dumps(dict(layer_radius_nm=radius, gaussian_T=row["T"])))


# Reserve 0.05 nm on each process bound and tighten the training
# leakage target. This local search still sees common scales only.
restart = dict(request, max_evaluations=100, source="synthetic reserved tolerances")
restart["stack"] = dict(request["stack"], layers=[
    dict(l, bounds_nm=[50.05, 109.95]) for l in layers])
restart["targets"] = [dict(request["targets"][0], weight=1, limit=.12),
                      *request["targets"][1:]]
run = run_case(restart)["result"]
new = run["quantized"]
print(json.dumps(dict(restart_ticks=new["ticks"], restart_binding=new["training"]["binding"])))
assert new["training"]["binding"]["score"] > run["initial"]["binding"]["score"]

# Reproduce a particular run independently of optimizer path differences.
revised_ticks = [203,220,305,435,246,321,229,401,301,361,220,362,290,378,245,346,264,384,280,356,241,366,277,367,242,361,276,384,244,353,250,397,238,301,209,367]
revised = [dict(l, thickness_nm=t*.25) for l, t in zip(layers, revised_ticks)]
assert len(revised) == 36
assert all(50 <= l["thickness_nm"]*scale+delta <= 110 for l in revised
           for scale in (.99, 1.01) for delta in (-.05, .05))
pump_rows = []
for pol in ("s", "p"):
    audit = dict(model, stack=dict(model["stack"], layers=revised),
                 layer_radius_nm=[.05]*37, polarization=pol)
    out = run_case(audit)["result"]
    assert out["status"] == "bounded"
    upper = max(row["max"] for row in out["intervals"])*(1-tail)+tail
    assert upper < .15
    pump_rows.append(dict(polarization=pol, angles=audit["range_deg"],
                          T=[min(i["min"] for i in out["intervals"]),
                             max(i["max"] for i in out["intervals"])],
                          evaluations=out["evaluations"], rectangles=len(out["intervals"])))
    print(json.dumps(dict(reserved_pump=pol, gaussian_upper=upper)))

signal_plate = dict(thick_matched,
                    layers=[dict(l, thickness_nm=l["thickness_nm"]*1.01) for l in revised])
results = run_case([dict(task="bandbound", stack=signal_plate, angle_deg=40, polarization=p,
                      range_nm=[550, 900], receiver=detector_curves(), max_intervals=4096,
                      tolerance=.008) for p in ("s", "p")])
band = [sum(row["result"]["mean_T"][i] for row in results)/2 for i in (0, 1)]
assert band[0] > .70
print(json.dumps(dict(reserved_signal_40_deg=band)))


# One set of offsets must act on the whole signal spectrum.
curves = detector_curves()
stress_stack = dict(signal_plate, back_layers=[
    dict(l, thickness_nm=l["thickness_nm"]*1.01) for l in matched])
for step in (10, 2):
    rows = []
    for w in range(550+step//2, 900, step):
        weight = w*interpolate(curves["power_W_nm"], w)*interpolate(curves["quantum_efficiency"], w)
        for pol in ("s", "p"):
            rows.append(dict(angle_deg=40, wavelength_nm=w, weight=weight, polarization=pol))
    check = run_case(dict(stress_stack, task="tolerance", samples=rows,
                       layer_radius_nm=[.05]*37))["result"]
    trial = check["challenges"]["T"]["minus"]
    print(json.dumps(dict(step_nm=step, center=check["nominal"]["T"], stressed_T=trial["T"],
                          linear=check["challenges"]["T"]["linear_change"])))
    assert trial["pass"] and trial["T"] < check["nominal"]["T"]

d = trial["thickness_nm"]
stress = dict(stress_stack,
              layers=[dict(l, thickness_nm=d[i]) for i, l in enumerate(revised)],
              back_layers=[dict(matched[0], thickness_nm=d[-1])])
results = run_case([dict(task="bandbound", stack=stress, angle_deg=40, polarization=p,
                      range_nm=[550, 900], receiver=curves, max_intervals=5200,
                      tolerance=.006) for p in ("s", "p")])
band = [sum(row["result"]["mean_T"][i] for row in results)/2 for i in (0, 1)]
assert band[0] > .70 and band[0] < trial["T"] < band[1]
print(json.dumps(dict(stress_signal_40_deg=band)))

# Treat every additive process offset, angle and common scale as
# continuous. The relaxation permits different extrema by wavelength.
for a in (40, 45):
    box = dict(task="bandbound", stack=dict(signal_plate, layers=revised),
               angle_deg=a, angle_range_deg=[a, a+.01], scale_range=[1.0099, 1.01],
               layer_radius_nm=[.05]*37, range_nm=[550, 900], receiver=curves,
               max_intervals=1000, tolerance=.001)
    r = run_case([dict(box, polarization=p) for p in ("s", "p")])
    interval = [sum(i["result"]["mean_T"][j] for i in r)/2 for j in (0, 1)]
    assert interval[1] > .70
    assert (interval[0] > .70) == (a == 45)
    print(json.dumps(dict(angle_box=box["angle_range_deg"], process_signal=interval)))

# On one physical specimen the signed offsets cannot switch between
# wavelengths. Retain that constraint and narrow the outer box.
for extent in (.01, .001):
    joint = dict(box, method="affine", angle_deg=40, angle_range_deg=[40, 40+extent],
                 scale_range=[1.01-extent/100, 1.01], max_intervals=3600)
    rows = [v["result"] for v in run_case([dict(joint, polarization=p) for p in ("s", "p")])]
    lower = sum(v["mean_T"][0] for v in rows)/2
    gain = sum(v["shared_gain"] for v in rows)/2
    assert lower-gain < .70 and gain > 0
    assert (lower > .70) == (extent == .001)
    print(json.dumps(dict(affine_extent=extent, lower=lower, shared_gain=gain)))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--export")
    output = parser.parse_args().export
    if output:
        from read_envelope import instrument

        channels, support = [], []
        for lo, hi in ((40, 40.01), (44.5, 45), (45, 45.5), (49.5, 50)):
            case = dict(box, angle_range_deg=[lo, hi], angle_deg=(lo+hi)/2,
                        method="affine", max_intervals=480, p_measure_fraction=[.5, .5])
            if lo == 49.5:
                case["p_probe_edges_nm"] = [550+i*350/64 for i in range(1, 64)]
            response = run_case(case)["result"]
            support.append(dict(angles=[lo, hi], bounds=response["split_support"],
                                windows=response["windows"]))
            for pol, r in response["polarized"].items():
                rate = r["unfiltered_e_s"]/r["incident_W"]
                channels.append(dict(angles=[lo, hi], polarization=pol,
                                     T=r["mean_T"], midpoint=r["midpoint_T"],
                                     layer_coefficients=r["layer_coefficients"],
                                     shared_gain=r["shared_gain"], panels=len(r["intervals"]),
                                     width_status=r["status"]))
        envelope = {"schema": "os-photonics/receiver-envelope/1", "source": "synthetic revised plate",
                    "signal_profile": "synthetic-counts-550-900", "receiver": curves,
                    "signal_nm": box["range_nm"], "signal_scale": box["scale_range"],
                    "signal": channels, "signal_split": support, "unfiltered_e_s_per_W": rate,
                    "pump": pump_rows, "pump_nm": audit["wavelength_range_nm"],
                    "pump_scale": audit["scale_range"], "layer_radius_nm": audit["layer_radius_nm"],
                    "stack": box["stack"], "pump_coherence": "all round-trip phases",
                    "signal_coherence": "incoherent returns",
                    "method": "anglebound plus affine bandbound", "phase_available": False}
        example = dict(signal_profile=envelope["signal_profile"], scale_range=[1.0099, 1.01],
                       pump=[dict(wavelength_nm=532, angle_deg=46, polarization="unknown", power_W=.001)],
                       signal=[dict(angle_deg=44.91, polarization=p, power_W=5e-10) for p in ("p", "s")])
        check = dict(example, signal=[dict(power_W=1e-9, angle_deg=49.8, p_measure_fraction=[.5,.5])])
        bounded = instrument(envelope, check)["signal"]["fraction"]
        exact = response["mean_T"]
        assert -1e-12 <= exact[0]-bounded[0] < .03126
        assert -1e-12 <= bounded[1]-exact[1] < .03126
        windows = response["windows"]
        assert len(windows) == 64
        # Hypothetical calibrated p bounds in each sub-band. Sum the
        # same multiplier across its cells before maximizing.
        for radius in (0., .05):
            floors = []
            for count in (1, 2, 4, 8, 16, 32, 64):
                step = 64//count
                lower = 0.
                for start in range(0, 64, step):
                    group = windows[start:start+step]
                    lower += max(sum(cell["weight"]*(l+m*.5-abs(m)*radius)
                                     for cell, (m, l, _) in zip(group, column))
                                 for column in zip(*(cell["split_support"] for cell in group)))
                floors.append(lower)
            assert all(b >= a-1e-12 for a, b in zip(floors, floors[1:]))
            if radius == 0:
                assert abs(floors[0]-bounded[0]) < 1e-8
            print(json.dumps(dict(local_p_half_width=radius, dyadic_lower=floors)))
        print(json.dumps(dict(fixed=response["constant_split_T"], allocated=exact, compact=bounded)))
        result = instrument(envelope, example)
        assert result["pump"]["fraction"][1] < .15
        assert result["signal"]["fraction"][0] > .7
        same = instrument(envelope, dict(example, common_signal_footprint=True))
        assert same["signal"]["supported_rows"] == 2
        assert same["signal"]["fraction"][0] >= result["signal"]["fraction"][0]
        print(json.dumps(dict(registered_signal=same["signal"])))
        missing = instrument(envelope, dict(example, scale_range=[.99, 1.01]))
        assert missing["signal"]["fraction"] == [0, 1] and not missing["pump"]["uncovered_W"]
        extra = dict(example["signal"][0], angle_deg=42)
        mixed = instrument(envelope, dict(example, signal=example["signal"]+[extra]))
        assert mixed["signal"]["uncovered_W"] == extra["power_W"]
        with open(output, "x", encoding="utf8") as stream:
            json.dump(envelope, stream, allow_nan=False, indent=2)
        print(json.dumps(dict(receiver_example=result, partial=mixed)))

_worker_scope.close()
