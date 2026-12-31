"""Independent dense covariance for repeated synthetic image frames."""
from math import isclose

from os_photonics.aperture_camera import solve
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
obs = case["observations"]
obs.append(dict(obs[0], id="repeat", raw_DN=[[76]]))
case.update(criterion=dict(holdout_ids=["blind","repeat"], max_chi2=5, max_joint_chi2=10))
report = solve(**case)
decision = report["acceptance"]
assert decision["status"] == "pass"
check = report["comparison"]
# Covariance in equivalent DN. Dark σ=1, flat σ=2, common scale σ=3/200.
residuals = [f["pixels"][0][0]["residual_W"]/8e-14 for f in check["frames"]]
def cov(x, y):
    return (x-1)*(y-1)+4*x*y+2.25*x*y
a = 1+70/2+cov(.7,.7)
b = cov(.7,.66)
d = 1+66/2+cov(.66,.66)
x,y = residuals
expected = (d*x*x-2*b*x*y+a*y*y)/(a*d-b*b)
assert isclose(expected, decision["joint"]["chi2"], rel_tol=1e-12)
assert expected < sum(r["chi2"] for r in decision["frames"])
case["criterion"]["max_joint_chi2"] = expected/2
failed = solve(**case)["acceptance"]
assert failed["status"] == "fail" and all(r["status"] == "pass" for r in failed["frames"])
obs[1]["raw_DN"] = [[None]]
unknown = solve(**case)["acceptance"]
assert unknown["status"] == "unresolved" and unknown["joint"]["chi2"] is None
case["criterion"]["holdout_ids"] = ["blind"]
single = solve(**case)["acceptance"]
assert isclose(single["joint"]["chi2"], single["frames"][0]["chi2"], rel_tol=1e-12)
