"""Synthetic transient transfer, mode decay and blind independence."""
import json
import numpy as np
from os_photonics import film_array as fa

# Independently integrate the common and difference modes of an unilluminated
# two-patch network. The single cell response includes the mean slab rise.
case = fa.example()["exposures"]["part"]
case["process"] = {"batch": {}}
for patch in case["patches"].values():
    patch["states"] = []
R = 1/(2e4*1e-9) + 90e-9/(3*2*1e-9)
C = 2e6*1e-9*90e-9
rates = np.array([1/R, 1/R+2*200*90e-9])/C
duration = 6e-6
errors = []
for n in (4, 16):
    dt = duration/n
    case["transient"] = dict(capacity_J_m3K=[2e6], initial_K=dict(left=[320], right=[300]),
                             frames=[dict(step_s=dt, steps=n, power_scale=dict(left=0, right=0))])
    result = fa.solve(**case)
    assert result["status"] == "converged" and len(result["history"]) == n
    for i, step in enumerate(result["history"], 1):
        modes = 10*(1+dt*rates)**(-i)
        mean, diff = modes
        actual = np.array([p["temperature_K"][0]-300 for p in step["patches"].values()])
        np.testing.assert_allclose(actual, [mean+diff, mean-diff], rtol=0, atol=1e-10)
        assert abs(step["balance_W"]) < 1e-16
        assert abs(step["time_s"]-i*dt) < 1e-18
    errors.append(float(np.max(abs(modes-10*np.exp(-duration*rates)))))
assert errors[1] < errors[0]/3
print("maximum modal error K", errors)

job = json.loads(json.dumps(fa.transient_example()))
trial = fa.design(**job)
hot = trial["hot"]
assert trial["status"] == "local_candidates" and hot["point_status"] == "pass"
fit = hot["fits"]["nominal"]
assert fit["terminated"]
np.testing.assert_allclose([fit["coordinates"][k] for k in ("run", "clock")],
                           [.4, -.35], atol=1e-7, rtol=0)
report = hot["reports"]["nominal"]
assert report["calibration"] == "retained"
history = report["thermal"]["part"]["history"]
assert history[-1]["patches"]["left"]["storage_W"][0] < 0
assert history[-1]["patches"]["right"]["slice_W"] == [0]
assert all(abs(step["balance_W"]) < 1e-15 for step in history)
# Independent normal incidence Airy series and Hermitian projection for a
# quadrature p input. The displaced face is the phase origin at each step.
t = history[1]["patches"]["left"]["temperature_K"][0]
run, clock = (fit["coordinates"][k] for k in ("run", "clock"))
index = 2+.1j+(.003+.001j)*(t-300)
d = 90*(1+.03*run)*(1+.0001*(t-300))
prop = np.exp(2j*np.pi*index*d/600)
r = (1-index)/(1+index)
trans = prop*(1-r*r)/(1-(r*prop)**2)*np.exp(.2j*clock)
pred = report["predictions"]["part"]["complex_sqrt_W"]
for name, amplitude in (("linear", .04), ("elliptic", .6*.04 + .8*.01)):
    assert abs(complex(*pred[name])-trans*amplitude) < 1e-14
print(fit, pred)

# Blind data, system and process bounds must never change the fitted axes.
job["study"]["observations"][1]["disks"]["elliptic"]["center_sqrt_W"] = [0, 0]
job["seed"]["materials"]["H"]["bounds_nm"][1] = 92
bad = fa.design(**job)
assert bad["status"] == "outside_process"
assert bad["violations"][0]["thickness_nm"] == 90*1.03
assert bad["hot"]["point_status"] == "validation_failed"
assert bad["hot"]["fits"] == hot["fits"]
assert bad["hot"]["reports"]["nominal"]["predictions"] == report["predictions"]

job["study"]["observations"][1]["setup"] = "coupon"
job["study"]["max_nfev"] = 1
try:
    fa.design(**job)
except ValueError as exc:
    assert "separate hot" in str(exc)
else:
    raise AssertionError("blind exposure reused")
