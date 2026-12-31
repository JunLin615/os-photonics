"""Synthetic mixed standards, analytic glass interface and blind transfer."""
import json
from itertools import product
from math import isclose

from os_photonics.film_instrument import calibrate, propagate, read


def ray(w, a, s, p):
    return dict(wavelength_nm=w, angle_deg=a,
                sp_sqrt_W=[[v.real*.01, v.imag*.01] for v in (s, p)])


def current(rays):
    total = 3e-8
    for r in rays:
        s, p = [complex(*z) for z in r["sp_sqrt_W"]]
        # Elliptical polarizer plus unpolarized background.
        total += .1*(abs(s)**2+abs(p)**2) + (
            r["wavelength_nm"]/2000 * (1+r["angle_deg"]/100) * abs(s+.4j*p)**2)
    return total


rows = []


def add(rays, split="fit"):
    rows.append(dict(id=str(len(rows)), rays=rays, split=split, kind="synthetic",
                     current_A=current(rays), sigma_A=1e-9*(1+len(rows))))


add([])
grid = dict(wavelengths_nm=[500, 700], angles_deg=[0, 30],
            port="transmission", source="synthetic bench")
background = ray(608, 13, .3, -.4j)
for w, a, (s, p) in product([500, 700], [0, 30], [(1, 0), (0, 1), (1, 1), (1, 1j)]):
    add([ray(w, a, s, p), background])

trial = [ray(587, 9, .6j, .8), ray(641, 16, 1, .2+.1j)]
add(trial, "standard")
add([ray(850, 20, 1, 1)], "material")
model = json.loads(json.dumps(calibrate(observations=rows, **grid), allow_nan=False))
assert model["status"] == "physical" and model["rank"] == 17
assert model["evidence_counts"]["product"] == {"measured": 0, "synthetic": 0}
assert model["residuals"][-1]["missing_indices"] == [0]
assert abs(model["residuals"][-2]["residual_A"]) < 1e-16
assert read(model, [background, ray(710, 1, 0, 1)])["current_A"] is None
assert isclose(read(model, [])["calibration_sigma_A"], 1e-9, rel_tol=1e-10)
assert isclose(read(model, trial)["current_A"], current(trial), rel_tol=1e-12)
assert isclose(read(model, rows[4]["rays"])["calibration_sigma_A"], 5e-9, rel_tol=1e-10)
glass = dict(substrate_n=1.5)
beam = [ray(600, 0, 1, 1j)]
out = propagate(glass, beam, port=model["port"])
expected = 3e-8 + .96*(current(beam)-3e-8)
assert isclose(read(model, out)["current_A"], expected, rel_tol=1e-12)
add(out, "product")
rows[-1]["current_A"] += 1e-6
blind = calibrate(observations=rows, **grid)
assert model["response_A_W"] == blind["response_A_W"]
assert isclose(blind["residuals"][-1]["residual_A"], -1e-6, rel_tol=1e-10)
poor = calibrate(observations=rows[:16], **grid)
assert read(poor, trial)["status"] == "rank_deficient"
rows[1]["current_A"] = -1e-3
bad = calibrate(observations=rows, **grid)
assert read(bad, trial)["status"] == "nonphysical"
print(read(model, trial), read(model, out), blind["residuals"][-1])
assert blind["independent_measurements"]["product"] == "missing"
assert blind["independent_measurements"]["material"] == "missing"
# Actual layer and nonzero incidence. Compare independent Airy formulas.
from cmath import exp
from math import pi, sqrt
stack = dict(glass, layers=[dict(n=2, thickness_nm=81)])
incident = [ray(631, 30, 1, 1j)]
r = propagate(stack, incident, port="reflection")[0]
q = [sqrt(n*n-.25) for n in (1, 2, 1.5)]
phase = exp(4j*pi*81*q[1]/631)
for pol, admittance in enumerate((q, [n*n/x for n, x in zip((1, 2, 1.5), q)])):
    a, b, c = admittance
    x, y = (a-b)/(a+b), (b-c)/(b+c)
    coeff = (x+y*phase)/(1+x*y*phase)
    assert abs(complex(*r["sp_sqrt_W"][pol]) - coeff*(1j**pol)*.01) < 1e-15
