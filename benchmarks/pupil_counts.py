"""Fixed count families, shared unit response and synthetic leakage decisions."""
from math import sqrt, comb
from os_photonics.pupil_counts import prepare, solve

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
a, b = [.73, .75], [-.01, .01]
design = dict(source="synthetic two lobes", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=a, v=b, incident_W=.5), dict(u=b, v=a, incident_W=.5)],
              tiles=[4, 4], angle_panels=16)
assessment = dict(calibration_source="synthetic", weight_error=1/510, chromatic_error=.005)
common = dict(center_nm=5.32, scale=.01, pilot=[.003, .001], target=[.003, .001])
independent = dict(center_nm=.1, scale=.0001, shift=[.0001, .0001])
budget = dict(source="synthetic common scale", common=common, independent=independent,
              fwhm_nm=[.4, .5], spectral_panels=2)
config = dict(source="synthetic detector", kind="synthetic", unit_ratio=[.8, 1.6],
              linear_poisson=True, alpha=.05, simultaneous=True, unsaturated=True, shared_ratio=True)


def frame(name, count, y):
    return dict(id=name, pattern=name, count=round(count*1.2*y)+3, reference_count=count+1,
                signal_dark=dict(count=300, duration_ratio=100),
                reference_dark=dict(count=100, duration_ratio=100), stable_background=True)


for n in (200, 1000000):
    frames = [frame("clear", 2*n, 1), frame("negative", n, .95)]
    result = solve(design=design, assessment=assessment, budget=budget,
                   observation=dict(config, frames=frames))
    gain = result["observation"]["calibrated_ratio"]
    print("On/off", n, gain, result["budget"]["shared_all"])
    assert gain[0] <= 1.2 <= gain[1]
    assert result["status"] == ("below" if n == 1000000 else "unresolved")
    assert result["budget"]["independent_box"]["status"] == "unresolved"


def pair(name, k, ref):
    return dict(id=name, pattern=name, count=k, reference_count=ref, independent_dark_free=True)


# Reuse known aperture B's normalized means from pupil_weighted.py.
# Compare separate hard calibration assumptions, retaining both results.
fixed = dict(design, target=[dict(u=[.62, .78], v=[-.04, .04], incident_W=1, polarization="p")],
             tiles=[64, 1])
settings = dict(assessment, shift_u=[-.003, .003], shift_v=[-.001, .001])
frames = [pair("positive", 747881, 1000000), pair("negative", 489576, 1000000)]
for upper, panels in [(1.6, 16), (1.2, 1), (1.2, 4), (1.2, 16)]:
    raw = dict(config, unit_ratio=[.8, upper], frames=frames, panels=panels)
    r = solve(design=fixed, assessment=settings, observation=raw)
    assert r["status"] == ("above" if (upper, panels) == (1.2, 16) else "unresolved")
    assert r["residual_W"][0] < .00420694 < r["residual_W"][1]
    print("Dark-free", upper, panels, r["status"], r["residual_W"])


# Conditional coverage from an independent direct binomial sum for
# two small totals, with g=1.2 and F=.4 for the shaded observation.
def pmf(k, n, odds):
    return comb(n, k)*odds**k/(1+odds)**n


covered = 0.
for i in range(9):
    for j in range(12):
        data = [pair("clear", i, 8-i), pair("positive", j, 11-j)]
        p = prepare(**config, frames=data, panels=4)
        if p["status"] != "prepared":
            continue
        for family in p["reading_family"]:
            observation = family["positive"]
            g, h = observation["gain"]
            l, u = observation["reading"]
            if g <= 1.2 <= h and l <= .48 <= u:
                covered += pmf(i, 8, 1.2)*pmf(j, 11, .48)
                break
assert .95 <= covered <= 1+1e-13
print("Conditional covered probability", covered)

zero = [pair("positive", 0, 0)]
assert prepare(**config, frames=zero)["products"]["positive"] == (0., 1.6)
assert prepare(**dict(config, frames=zero, unsaturated=False))["status"] == "unresolved"
conflict = [pair("clear", 900000, 1000000), pair("negative", 1400000, 1000000)]
assert prepare(**config, frames=conflict)["status"] == "incompatible"
