"""Independent normal-incidence transfer matrices and joint evidence gates."""
import json
import numpy as np
from os_photonics import film_feedback as ff

args = json.loads(json.dumps(ff.example()))
report = json.loads(json.dumps(ff.screen(**args), allow_nan=False))
assert report["status"] == "pass"
assert [r["witness"] for r in report["reports"].values()] == ["retained"]+["excluded"]*3
assert set(report["thermal"]["b"]) == {"witness"}
part = report["thermal"]["a"]["part"]
assert part["status"] == "converged" and part["cells"] == [[0, 0], [0, 1]]
np.testing.assert_allclose(report["reports"]["0"]["predictions"]["test"]["nominal_A"], .36)

# Reconstruct [Ey,-Z0Hx] backwards from a unit transmitted wave at the heated state.
# Use scalar characteristic matrices only. Scale to one incident watt at the front.
electric, magnetic = 1., 1.
flux = [1.]
for t in reversed(part["temperature_K"]):
    n = 2+.1j+.003*(t-300)
    phi = 2*np.pi*n*37.5*(1+1e-4*(t-300))/600
    c, s = np.cos(phi), -1j*np.sin(phi)
    electric, magnetic = c*electric+s*magnetic/n, s*n*electric+c*magnetic
    flux.append((electric.conjugate()*magnetic).real)
trans = 2/(electric+magnetic)
refl = (electric-magnetic)/(electric+magnetic)
heat = np.diff(flux)[::-1]*abs(trans)**2
np.testing.assert_allclose(part["slice_W"], heat, atol=2e-14, rtol=0)
np.testing.assert_allclose(part["temperature_K"], 300+np.array([[60,20],[20,40]])@heat,
                           atol=1e-8, rtol=0)
np.testing.assert_allclose(report["current_hulls_A"]["check"], 2*abs(trans)**2, atol=1e-14)
np.testing.assert_allclose(report["current_hulls_A"]["reflected"], abs(refl)**2, atol=1e-14)
print(heat, part["temperature_K"], part["residuals_K"], report["current_hulls_A"])

exposure = args["exposures"]["part"]
def repeat(**changes):
    return ff.solve(process={"run": {}}, **dict(exposure, **changes))
assert repeat(max_steps=1)["status"] == "unresolved"
assert repeat(valid_K=[290, 301])["status"] == "outside_domain"
cold = repeat(resistance_K_W=[[0,0],[0,0]])
assert abs(cold["slice_W"][0]-heat[0]) > 1e-5
both = repeat(states=2*exposure["states"], resistance_K_W=[[0,0],[0,0]])
np.testing.assert_allclose(both["slice_W"], 2*np.array(cold["slice_W"]))
# A receiver cannot select a different drift after observing the held-out product.
args["observations"][0]["current_A"] = .396
shifted = ff.screen(**args)
assert shifted["reports"]["1"]["witness"] == "retained"
np.testing.assert_allclose(shifted["current_hulls_A"]["check"], 2*abs(trans)**2+.03)
args["observations"][1].update(current_A=2*abs(trans)**2, tolerance_A=.001)
assert ff.screen(**args)["status"] == "validation_failed"
args["observations"][0]["current_A"] = .36
assert ff.screen(**args)["status"] == "pass"
exposure["max_steps"] = 1
bad = ff.screen(**args)
assert bad["status"] == "unvalidated" and bad["current_hulls_A"]["check"] is None
exposure.update(max_steps=20)
exposure["states"][0]["wavelength_nm"] = 610
assert ff.screen(**args)["reports"]["0"]["predictions"]["check"]["status"] == "uncovered"
args["observations"][0]["id"] = "T0"
try:
    ff.screen(**args)
except ValueError:
    pass
else:
    raise AssertionError("calibration record reused")
