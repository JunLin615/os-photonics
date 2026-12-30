"""Exercise installed example parity, budget rejection and a displaced pupil."""
import json
import subprocess
import sys
import unittest

from os_photonics.utilities import guide
from os_photonics.shell_study import compare

page = guide("shell_study")
case = page["example"]
run = [sys.executable, "-I", "-m", "os_photonics"]
example = subprocess.check_output(run+["--python-example", "shell_study"])
assert json.loads(example) == case
actual = json.loads(subprocess.check_output(run[:-1]+["os_photonics.shell_study"], input=example))
assert actual == compare(**case) and actual["status"] == "within_limits"
assert actual["fine"]["force_N"][0] < 0
strict = compare(**dict(case, limits=dict(case["limits"], mode_l1_W=0)))
assert strict["status"] == "unresolved" and strict["failed"] == ["mode_l1_W"]
with unittest.TestCase().assertRaises(ValueError):
    compare(**dict(case, fine=case["coarse"]))
focus = dict(case, beam=dict(na=.8, power_W=.001, basis="radial", charge=1, focus_nm=[25,-12,40]),
             coarse=dict(case["coarse"], pupil_radial=8, pupil_azimuth=21),
             fine=dict(case["fine"], pupil_radial=12, pupil_azimuth=33),
             limits=dict(force_N=1e-20, torque_Nm=1e-27, net_W=1e-12, heat_W=1e-12,
                         mode_l1_W=1e-12, balance_W=1e-12))
assert compare(**focus)["status"] == "within_limits"

# Same power, opposite phase. Relative checks must not pass on zero signal.
import numpy as np
from os_photonics.shell_study import _channel

def field(z):
    return dict(power_W=[0, 0, abs(z)**2],
                radiation=dict(order=1, U_nm=np.array([0, 0, z]), V_nm=np.zeros(3)))

budget = dict(m=1, min_power_W=0, relative_field=.005, relative_power=.005)
phase = _channel(field(1j), field(-1j), budget)
assert phase["relative_power"] == 0 and phase["relative_field"] == 2 and not phase["passed"]
zero = _channel(field(0), field(0), budget)
assert not zero["resolved"] and zero["relative_field"] is None
for limits in ([budget, budget], [dict(budget, m=100)], [dict(budget, relative_power=-1)]):
    with unittest.TestCase().assertRaises(ValueError):
        compare(**case, mode_limits=limits)
checked = dict(case, mode_limits=[budget, dict(budget, m=0, min_power_W=1)])
report = json.loads(subprocess.check_output(run[:-1]+["os_photonics.shell_study"],
                                            input=json.dumps(checked).encode()))
assert report["status"] == "unresolved" and report["failed"] == ["m=0"]
assert report["mode_checks"][0]["passed"]
