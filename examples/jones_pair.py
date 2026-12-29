"""Calibrated synthetic R,T phase steps for a tilted absorbing crystal."""
import cmath
import json
import math
from os_photonics import solve

plate = {"task":"oblique","wavelength_nm":600,"angle_deg":35,"substrate_n":1.5,"layers":[{"n_o":[1.5,0.03],"n_e":[1.7,0.06],"axis":[1,1,1],"thickness_nm":100}]}
truth = solve(plate)["result"]
kx = math.sin(math.radians(plate["angle_deg"]))


def admittance(n):
    q = math.sqrt(n*n-kx*kx)
    return n*n/q, q


def measurements(side, gauge, dose):
    yi = admittance(1.)
    yo = admittance(1. if side == "r" else plate["substrate_n"])
    rows = []
    for i in range(2):
        for j in range(2):
            # Fixed tangential x,y, for both directions. Normal power basis.
            z = complex(*truth[side][i][j])*math.sqrt(yo[i]/yi[j])
            error = 1e-16
            frames = []
            for step in range(4):
                t = math.pi*step/2
                y = 2e-12*(z*cmath.exp(1j*(gauge-t))).real+1e-14*(2*i+j)
                frames.append(dict(phase_rad=t, phase_error_rad=1e-5, saturated=False,
                                   balanced_W=y, error_W=error))
            if dose:
                # Equal incident and reference powers of 1 pW. A lossless
                # balanced coupler divides their sum between two detectors.
                total = 1+abs(z)**2
                for f in frames:
                    t = f["phase_rad"]
                    diff = 2*(z*cmath.exp(1j*(gauge-t))).real
                    del f["balanced_W"], f["error_W"]
                    f.update(seconds=dose*6.62607015e-34*299792458/600e-9/1e-12,
                             plus_e=round(dose*.8*(total+diff)/2),
                             minus_e=round(dose*.6*(total-diff)/2))
            rows.append(dict(id=f"{side}{i}{j}", split="fit", incident=j, analyzer=i,
                             frames=frames, scale_W=[1e-12, 0]))
    return rows


def reconstruct(gauge, dose=None):
    q = dict(task="jonesfit", probe_stokes_W=[2., .3, -.5, 1.4], source="synthetic oblique recursion", specimen="tilted plate",
             kind="synthetic", instrument="balanced", frame="entrance xy reflection",
             wavelength_nm=600, common_reference=True, stationary=True,
             observations=measurements("r", 0, dose),
             other_port=dict(frame="exit xy transmission", same_input_basis=True,
                             orthogonal_output=True, common_reference=True,
                             observations=measurements("t", gauge, dose)))
    if dose:
        q.update(counting=dict(model="poisson", alpha=.01, qe=[.8,.6], source="ideal pair"))
    return solve(q)["result"]


result = reconstruct(0.)
rotated = reconstruct(.7)
assert result["status"] == "passive_cover"
assert abs(result["nominal_peak"]-rotated["nominal_peak"]) < 1e-10
for a, combined in zip(truth["A"], result["nominal_basis_power"]):
    assert abs(a+combined-1) < 1e-10

# Apply the peak input to the original tangential field matrices.
y = admittance(1.)
e = [complex(*v)/math.sqrt(w) for v, w in zip(result["nominal_peak_input"], y)]
power = 0.
for side, n in (("r", 1.), ("t", plate["substrate_n"])):
    for row, w in zip(truth[side], admittance(n)):
        power += w*abs(sum(complex(*v)*a for v, a in zip(row, e)))**2
assert abs(power-result["nominal_peak"]) < 1e-10
assert power > max(result["nominal_basis_power"])
print(json.dumps(dict(basis=result["nominal_basis_power"], peak=power,
                      bounds=result["maximum_power"])))


probe = solve({"task": "examples"})["jonesfit"]
row = probe["observations"][1]
row.update(scale_W=[-2e-12, 0], calibration=dict(source="synthetic",
           magnitude=[.99, 1.01], phase_rad=.05))
bounded = solve(probe)["result"]
assert bounded["holdouts"][0]["gap_W"][1] > 7.3e-13
row["calibration"]["phase_rad"] = math.pi
uncertain = solve(probe)["result"]
assert uncertain["holdouts"][0]["overlap"] and uncertain["status"] == "passivity_unresolved"


for photons, status in [(1000, "passivity_unresolved"), (10**7, "passive_cover")]:
    fit = reconstruct(.7, photons)
    lo, hi = fit["maximum_power"]
    assert lo <= power <= hi and fit["status"] == status
    print(json.dumps(dict(incident_photons_per_frame=photons, peak_bounds=[lo, hi],
                          family_alpha=fit["family_alpha"], status=status)))

# Compare both measured port bounds to the independent forward solver.
direct = solve(dict(plate, task="stokes", stokes_W=[2., .3, -.5, 1.4]))["result"]
for port, key in [("first", "reflected_W"), ("second", "transmitted_W")]:
    p = direct[key][0]
    assert abs(result[port]["probe"]["nominal_W"]-p) < 1e-11
    low, high = fit[port]["probe"]["bounds_W"]
    assert low <= p <= high
    print(json.dumps(dict(port=port, direct_W=p, inferred_W=[low, high])))

# Round-trip one fitted port without raw frames, then use the standalone reader.
import subprocess
import sys
from os_photonics import jonesmodel

model = jonesmodel.compact(fit, evidence="examples/jones_pair.py synthetic 1e7", port="second")
query = dict(frame=model["frame"], wavelength_nm=600, stokes_W=[2.,.3,-.5,1.4])
payload = json.dumps(dict(model=model, probe=query))
standalone = json.loads(subprocess.check_output(
    [sys.executable, "-I", jonesmodel.__file__], input=payload, text=True))
lo,hi = standalone["bounds_W"]
assert lo <= direct["transmitted_W"][0] <= hi and standalone["family_alpha"] == .01
assert jonesmodel.receive(model, **dict(query, wavelength_nm=600.1))["status"] == "uncovered"
assert jonesmodel.receive(model, **dict(query, frame="other"))["bounds_W"] == [0,2.]
for sign in (-1,1):
    h = 1/math.sqrt(2)
    analyzer = [[h,0],[0,h*sign]]
    probe = jonesmodel.receive(model, analyzer=analyzer, **query)
    expected = (direct["transmitted_W"][0]-sign*direct["transmitted_W"][3])/2
    assert probe["bounds_W"][0] <= expected <= probe["bounds_W"][1]
    print(json.dumps(dict(sign=sign, analyzer_W=expected, model=probe)))
try:
    jonesmodel.compact(uncertain, evidence="ambiguous")
except ValueError:
    pass
else:
    raise AssertionError("exported ambiguous calibration")
if len(sys.argv)>1:
    with open(sys.argv[1],"x",encoding="utf8") as stream:
        stream.write(payload)


# Only linear analyzer readings. Two opposite circular beams satisfy all three.
unit = dict(model, center=[[[1,0],[0,0]],[[0,0],[1,0]]], frobenius_radius=0.,
            evidence="synthetic identity", specimen="identity", family_alpha=None,
            source="analytic", instrument="ideal", holdout_count=0)
linear = [dict(response=row, interval_W=[.5,.5], saturated=False)
          for row in ([.5,.5,0,0],[.5,-.5,0,0],[.5,0,.5,0])]
reading = dict(limit_W=1., evidence="synthetic bounds", readings=linear)
probe = dict(frame=unit["frame"], wavelength_nm=600, analyzer=[[h,0],[0,-h]], polarimeter=reading)
wide = jonesmodel.receive(unit, **probe)
assert wide["bounds_W"][0] < 1e-8 and wide["bounds_W"][1] > 1-1e-8
linear.append(dict(response=[.5,0,0,.5],interval_W=[.89,.91],saturated=False))
narrow = jonesmodel.receive(unit, **probe)
lo, hi = narrow["bounds_W"]
assert .88999 < lo <= .89 and .91 <= hi < .91001
for power in [.89,.9,.91]:
    actual = jonesmodel.receive(unit,wavelength_nm=600,frame=unit["frame"],
        stokes_W=[1,0,0,2*power-1],analyzer=probe["analyzer"])
    assert abs(actual["nominal_W"]-power)<1e-12
print(json.dumps(dict(linear_only_W=wide["bounds_W"], with_circular_W=[lo,hi])))
linear[-1]["saturated"] = True
try:
    jonesmodel.receive(unit, **probe)
except ValueError:
    pass
else:
    raise AssertionError("used clipped source monitor")
