"""Synthetic complex near-field superpositions and independent power sums."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import port_metric, port_receiver


def pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def sample(f, s, x, y):
    return dict(frequency_Hz=f, S=pairs(s), incident_gram=pairs(x.conj().T @ x),
                outgoing_gram=pairs(y.conj().T @ y))


x = np.array([[1, .6j], [0, .7], [.2, 0]])
y = np.array([[.1, .15j], [0, .3], [.1j, .05]])
s = np.array([[1.1, .15j], [.1-.3j, .4]])
a = np.array([.4+.3j, .5j])
request = dict(source="synthetic independent fields", channels=["p", "q"],
               reference_planes_nm=[10, 10], phase="exp(-iwt)", power_unit="W",
               max_condition=100, gain_tolerance=1e-10,
               samples=[sample("193e12", s, x, y), sample("194e12", s, x, 10*y)])
report = json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.port_metric"],
                                            input=json.dumps(request), text=True))
assert report["status"] == "solved"
assert [r["passive"] for r in report["samples"]] == [True, False]
lines = [dict(frequency_Hz="193e12", incident=pairs(a))]
answer = port_metric.apply(report=report, lines=lines)
np.testing.assert_allclose(answer["lines"][0]["native_outgoing"], pairs(s @ a), atol=1e-15)
np.testing.assert_allclose(answer["incident_power"], np.linalg.norm(x @ a)**2)
np.testing.assert_allclose(sum(answer["output_power"]), np.linalg.norm(y @ s @ a)**2)
assert abs(answer["incident_power"]-np.linalg.norm(a)**2) > .1
print(answer["incident_power"], sum(answer["output_power"]), report["samples"][0]["max_power_gain"])

# A pure Python consumer needs only the converted table and orthogonal amplitudes.
drive = {k: report[k] for k in ("source", "channels", "reference_planes_nm", "phase", "power_unit")}
power = np.linalg.qr(x)[1]
incident = np.sign(power.diagonal().real)*(power @ a)
drive.update(report=report, lines=[dict(frequency_Hz="193e12", incident=pairs(incident))])
out = json.loads(subprocess.check_output([sys.executable, "-IS", port_receiver.__file__],
                                         input=json.dumps(drive), text=True))
np.testing.assert_allclose(out["output_power"], answer["output_power"])

trial = port_metric.solve(**dict(request, max_condition=1.01))
assert trial["status"] == "unresolved" and trial["samples"][0]["S"] is None
with np.testing.assert_raises(ValueError):
    port_metric.apply(report=trial, lines=lines)
for i in range(4):
    bad = deepcopy(request)
    if i == 0:
        bad["samples"][1]["frequency_Hz"] = "193000000000000"
    elif i == 1:
        bad["reference_planes_nm"][1] = 20
    elif i == 2:
        bad["samples"][0]["incident_gram"][0][1][0] += .2
    else:
        bad["samples"][0]["outgoing_gram"] = pairs(np.ones((2, 2)))
    with np.testing.assert_raises(ValueError):
        port_metric.solve(**bad)
