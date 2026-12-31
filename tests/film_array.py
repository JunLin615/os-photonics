"""Synthetic lateral heat, scalar interference and hot-to-blind transfer."""
import json
from copy import deepcopy

import numpy as np

from os_photonics import film_array as fa

job = json.loads(json.dumps(fa.example()))
result = json.loads(json.dumps(fa.screen(**job), allow_nan=False))
base, warm = (result["reports"][name] for name in ("base", "warm"))
assert result["status"] == "pass" and base["calibration"] == "retained"
assert warm["calibration"] == "excluded" and "part" not in warm["thermal"]
assert .002 < warm["predictions"]["coupon"]["current_A"] < .003
assert warm["predictions"]["coupon"]["phase_rad"] > 2.1

# Independently solve the single air-film-air interface series for each patch.
# The net absorption is inferred from external power only.
part = base["thermal"]["part"]
temperatures, heat, fields = [], [], []
for name, amp in (("left", .04), ("right", .02)):
    p = part["patches"][name]
    t, = p["temperature_K"]
    temperatures.append(t)
    n = 2+.1j+(.003+.001j)*(t-300)
    propagation = np.exp(2j*np.pi*n*90*(1+.0001*(t-300))/600)
    r = (1-n)/(1+n)
    trans = amp*propagation*(1-r*r)/(1-(r*propagation)**2)
    refl = amp*r*(1-propagation**2)/(1-(r*propagation)**2)
    fields.append(trans)
    heat.append(amp*amp-abs(trans)**2-abs(refl)**2)
    np.testing.assert_allclose(p["slice_W"], [heat[-1]], atol=1e-16, rtol=0)
read = base["predictions"]["part"]
np.testing.assert_allclose(read["current_A"], 2*sum(abs(x)**2 for x in fields), atol=1e-14, rtol=0)
np.testing.assert_allclose(read["phase_rad"], np.angle(fields[0]), atol=1e-13, rtol=0)

# Exact common and differential thermal modes with one insulated face.
resistance = 1/(2e4*1e-9) + 90e-9/(3*2*1e-9)
edge = 200*90e-9
mean = 300+resistance*sum(heat)/2
diff = (heat[0]-heat[1])/(1/resistance+2*edge)
np.testing.assert_allclose(temperatures, [mean+diff/2, mean-diff/2], atol=1e-8, rtol=0)
np.testing.assert_allclose(part["edge_slice_W"], [[edge*diff]], atol=1e-16, rtol=0)
assert abs(part["balance_W"]) < 1e-16
print(temperatures, heat, edge*diff, read)

# Blind failure must survive and must not reselect the other process.
blind = deepcopy(job)
blind["observations"][1].update(center_rad=-.2, radius_rad=.01)
blind["observations"][0]["center_rad"] += 2*np.pi
bad = fa.screen(**blind)
assert bad["status"] == "validation_failed"
assert bad["reports"]["base"]["calibration"] == "retained"
assert bad["reports"]["base"]["predictions"] == base["predictions"]
assert bad["reports"]["base"]["blind"]["part"] == "outside"

# Unobservable phase is unknown even when current passes.
job["setups"]["part"]["phase"]["floor_W"] = 1.
assert fa.screen(**job)["status"] == "unvalidated"
job["observations"][1]["setup"] = "coupon"
try:
    fa.screen(**job)
except ValueError:
    pass
else:
    raise AssertionError("blind exposure reused in calibration")

args = dict(job["exposures"]["part"], process=dict(batch={}))
args["patches"]["right"]["states"] = []
args["layers"][0]["slices"] = 2
assert fa.solve(**dict(args, max_steps=1))["status"] == "unresolved"
assert fa.solve(**dict(args, valid_K=[290, 301]))["status"] == "outside_domain"
assert min(fa.solve(**args)["patches"]["right"]["temperature_K"]) > 300
isolated = fa.solve(**dict(args, edges=[]))
assert isolated["patches"]["right"]["temperature_K"] == [300, 300]
assert isolated["edge_slice_W"] == []
try:
    fa.solve(**dict(args, edges=2*args["edges"]))
except ValueError:
    pass
else:
    raise AssertionError("duplicate edge accepted")

# A design can meet both cold and hot optics yet violate a joint process limit.
design_job = fa.design_example()
trial = fa.design(**design_job)
assert trial["status"] == "pass"
assert trial["exposures"]["part"]["layers"][0]["thickness_nm"] == 90
design_job["seed"]["materials"]["H"]["bounds_nm"][1] = 91
trial = fa.design(**design_job)
assert trial["status"] == "outside_process" and trial["hot"]["status"] == "pass"
assert trial["violations"][0]["scenario"] == "warm"
print(trial["violations"])
