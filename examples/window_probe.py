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


# Different calibrated line shapes for the same physical instrument.
# Integrate each triangular lobe directly with a split at its peak.
def triangular(center, n):
    jobs = [dict(plate, wavelength_nm=center+.01*((j+.5)/n-1)) for j in range(2*n)]
    result = solve(jobs)
    return {key:sum((1-abs((j+.5)/n-1))*row["result"][key]/n
                    for j,row in enumerate(result)) for key in ("R","T","A")}


def curve(a, b):
    return dict(source="synthetic doublet",
                rows=[[531.99, 0], [532, a], [532.01, 0],
                      [532.19, 0], [532.2, b], [532.21, 0]])


main_line,side_line = [triangular(w, 32) for w in (532, 532.2)]
line,satellite = main_line["T"],side_line["T"]
direct = .95*line+.05*satellite
assert all(abs(triangular(w, 16)["T"]-value) < 1e-6
           for w, value in ((532, line), (532.2, satellite)))
slit = dict(task="slitbound", source=data["source"], kind="synthetic",
            instrument="two calibrated responses", specimen="nominal", angle_deg=50,
            polarization="p", target=curve(.95, .05), readings=[
                dict(id="mixed", response=curve(.25, .75), T=.25*line+.75*satellite, abs_error_T=.0001),
                dict(id="satellite", response=curve(0, 1), T=satellite, abs_error_T=.0001)])
lo, hi = solve(slit)["result"]["mean_T"]
# 3.8 times the mixed reading minus 2.8 times the satellite reading.
assert abs(lo-(direct-.00066)) < 1e-8 and abs(hi-(direct+.00066)) < 1e-8
slit["readings"][1]["response"]["calibration"] = dict(source="synthetic budget", tv=.003)
blur = solve(slit)["result"]["mean_T"]
assert hi < .03 < blur[1]
print(json.dumps(dict(triangular_T=direct, nominal_interval=[lo, hi], uncertain_interval=blur)))


# An aperture misses 0.3% of reflected light. No detector feedback.
R = .95*main_line["R"]+.05*side_line["R"]
A = .95*main_line["A"]+.05*side_line["A"]
U = .003*R
assert abs(1-R-direct-A)<1e-10 and abs(A)<1e-9
collected = R-U
inputs = [dict(id=row["id"],quantity="T",response=response,
               value=row["T"],abs_error=.0001) for row,response in
          zip(slit["readings"],[curve(.25,.75),curve(0,1)])]
inputs.append(dict(id="return",quantity="R",value=collected,abs_error=.0001,
                   response=curve(.95,.05)))
def audit(collection,quantity):
    return dict(task="spectralbalance",source=data["source"],kind="synthetic",
                angle_deg=50,polarization="p",specimen="nominal",
                instrument="synthetic calibrated apertures",collection=collection,
                readings=inputs,target=dict(quantity=quantity,response=curve(.95,.05)))
requests = [audit("partial",q) for q in ("missing","A","U")]+[audit("complete","A")]
missing,absorbed,escaped,wrong = [row["result"]["range"] for row in solve(requests)]
# Reconstruct the target with signed profile coefficients and independent
# absolute readout errors. The coating recipe never enters the inference.
center = 1-collected-3.8*inputs[0]["value"]+2.8*inputs[1]["value"]
for v,expected in zip(missing,[center-.00076,center+.00076]):
    assert abs(v-expected)<1e-8
assert missing[0]>0 and abs(center-U)<1e-9
assert absorbed[0]==escaped[0]==0 and wrong[0]>.002
assert all(abs(v[1]-missing[1])<1e-8 for v in (absorbed,escaped,wrong))
print(json.dumps(dict(omitted_return=U,film_absorption=A,missing=missing,
                      absorption=absorbed,uncollected=escaped,false_complete=wrong)))
