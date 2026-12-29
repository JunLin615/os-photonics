"""Synthetic rectangular spectrometer and independent held-out source bins."""
import json
import sys
from os_photonics import solve

with open(sys.argv[1], encoding="utf8") as stream:
    data = json.load(stream)
assert data["schema"] == "os-photonics/receiver-envelope/1"
plate = dict(data["stack"], task="backside", polarization="p", angle_deg=50,
             coherence=0)
measured = [[531, 533], [531, 532.01], [531.99, 533],
            [531, 532.21], [532.19, 533]]
held = [[531.99, 532.01], [532.19, 532.21]]


def averages(nodes):
    jobs = [dict(plate, wavelength_nm=a+(i+.5)*(b-a)/nodes)
            for a, b in measured + held for i in range(nodes)]
    values = [entry["result"]["T"] for entry in solve(jobs)]
    return [sum(values[i:i+nodes])/nodes for i in range(0, len(values), nodes)]


coarse, fine = averages(32), averages(64)
change = max(abs(a-b) for a, b in zip(coarse, fine))
assert change < 3e-7
bins = [dict(range_nm=span, power_W=p) for span, p in zip(held, [.00095, .00005])]
truth = sum(b["power_W"]*t for b, t in zip(bins, fine[-2:]))
assert 23e-6 < truth < 25e-6
for error in [1e-5, 1e-4]:
    readings = [dict(id=f"bin{i}", range_nm=span, T=fine[i], abs_error_T=error)
                for i, span in enumerate(measured)]
    cases = [dict(task="bandwindows", kind="synthetic", source=data["source"],
                  instrument="ideal rectangular response", specimen="nominal",
                  angle_deg=50, polarization="p", target_nm=held[0],
                  illumination=dict(source="synthetic line and satellite", bins=bins),
                  readings=readings[:n]) for n in [1, 3, 5]]
    regions = [entry["result"]["mixture"]["transmitted_W"] for entry in solve(cases)]
    assert all(lo <= truth <= hi for lo, hi in regions)
    assert regions[0][1] == .001 and regions[1][1] > 70e-6
    assert (regions[2][1] < 30e-6) == (error == 1e-5)
    print(json.dumps(dict(window_error=error, max_grid_change=change,
                          held_out_W=truth, leakage_W=regions)))

    if error == 1e-5:
        for radius in [5e-5, 1e-4]:
            case = dict(cases[-1], offset_radius_nm=radius)
            result = solve(case)["result"]["mixture"]["registration"]
            print(json.dumps(dict(offset_radius_nm=radius, joint=result)))
            if radius == 5e-5:
                assert result["transmitted_W"][1] < 30e-6
            else:
                assert result["high_W"] > 30e-6
