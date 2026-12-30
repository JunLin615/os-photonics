"""Installed CLI, homogeneous limit, beam scaling and material domain."""
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.radial_forecast import predict

page = guide("radial_forecast")
assert not page["requires_node"] and page["requires_python_packages"] == ["numpy"]
q = page["example"]
example = predict(**q)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.radial_forecast"],
                              input=json.dumps(q), text=True)
assert json.loads(cli) == example
if example["status"] == "missing_dependency":
    assert example["package"] == "numpy"
    sys.exit()

import numpy as np
from os_photonics.spherical_layers import standing

case = dict(q, gradients=[0], spin=-1, irradiance_W_m2=2000)
for level in predict(**case)["rows"][0]["levels"]:
    ref = standing(wavelength_nm=q["wavelength_nm"], radii_nm=[q["radius_nm"]],
                   indices=[complex(*q["mean_index"])], counter=1j, spin=1, irradiance_W_m2=1000,
                   order=level["order"], nodes=2*level["order"], angles_deg=q["angles_deg"])
    expected = [2*ref["axial_N"], -2*ref["torque_Nm"], 2*ref["net_W"], 0]
    for key in ("values", "from_field"):
        np.testing.assert_allclose(level[key], expected, rtol=1e-11, atol=0)
    s = np.array(level["amplitude"])@np.array([1, 1j])
    np.testing.assert_allclose(s, ref["amplitude"], atol=1e-12, rtol=0)
for change in (dict(mean_index=[1.5, -.01]), dict(gradients=[.11]), dict(spin=0),
               dict(angles_deg=[]), dict(radius_nm=0)):
    with np.testing.assert_raises(ValueError):
        predict(**dict(q, **change))

for nodes in (3, 5, 9):
    report = predict(**case, nodes=nodes)
    last = report["rows"][0]["levels"][-1]
    assert last["samples"][nodes//2] == 0 and len(last["terms"]) == nodes
    np.testing.assert_allclose(last["values"], expected, rtol=1e-11, atol=0)
with np.testing.assert_raises(ValueError):
    predict(**case, nodes=4)

# The exported series uses x=10d and each column is one physical flux.
for n in (3, 5, 9):
    study = predict(**dict(q, nodes=n, gradients=[-.1, -.012, 0., .036, .1]))
    for row in study["rows"]:
        for model, level in zip(study["models"], row["levels"]):
            assert model["order"] == level["order"]
            result = np.polynomial.chebyshev.chebval(10*row["d"], np.array(model["coefficients"]))
            np.testing.assert_allclose(result, level["values"], rtol=1e-12, atol=0)
assert "models" not in example
