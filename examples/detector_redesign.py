"""Receiver-weighted redesign. All coatings, targets and spectra are synthetic."""
import argparse
import json
from read_plate import instrument
from os_photonics import solve
from recipe_challenge import detector_curves
from robust_dichroic import candidate


def interpolate(curve, w):
    rows = curve["rows"]
    for (a, x), (b, y) in zip(rows, rows[1:]):
        if a <= w <= b:
            return x+(y-x)*(w-a)/(b-a)
    raise ValueError(w)


def make_request():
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
    return request


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--export", metavar="PLATE_JSON", help="write a new nominal plate model")
    args = parser.parse_args()
    receiver = detector_curves()
    request = make_request()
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

    if args.export:
        table_request = dict(task="response", source="synthetic doubled D490, nominal ticks, bare back",
                             device=dict(stack, task="backside", substrate_thickness_nm=1e6, coherence=0),
                             channels=[dict(angle_deg=45, polarization=p) for p in ("s", "p")],
                             wavelengths_nm=[532, 550, 600, 700, 800, 900],
                             adaptive=dict(enclose=True, max_depth=9, atol=0.03, max_step_nm=10))
        table = solve(table_request)["result"]
        assert table["unresolved_intervals"] == 0
        # Retain optimization settings, process evidence and inputs alongside the power rows.
        table["design_record"] = dict(request=request, ticks=design["ticks"], search_status=fit["status"],
                                      evaluation_count=fit["evaluations"], training=design["training"],
                                      receiver=receiver)
        with open(args.export, "x", encoding="utf-8") as stream:
            json.dump(table, stream, allow_nan=False)
        with open(args.export, encoding="utf-8") as stream:
            table = json.load(stream)
        rays = [dict(wavelength_nm=w, angle_deg=a, polarization=p, power_W=1e-6, band="test")
                for w, a, p in [(532, 45, "p"), (581.375, 45, "s"), (687.25, 45, "p"),
                                 (901, 45, "s"), (550, 44, "p")]]
        readout = instrument(table, rays)
        engine = solve(dict(task="beam", source="synthetic integration", spectrum=table,
                            rays=rays))["result"]["bands"]["test"]
        assert abs(readout["uncovered_W"]-2e-6) < 1e-15
        for fraction, watts in zip(engine["enclosed_T"], readout["transmitted_range_W"]):
            assert abs(fraction*engine["incident_W"]-watts) < 1e-15
        independent = instrument(table, rays[:3])
        full = solve([dict(table["device"], **ray) for ray in rays[:3]])
        total = sum(r["power_W"]*v["result"]["T"] for r, v in zip(rays, full))
        lo, hi = independent["transmitted_range_W"]
        assert lo <= total <= hi
        print(json.dumps(dict(knots=len(table["rows"]), external_reader=readout,
                              direct_W=total, covered_range_W=[lo, hi])))
