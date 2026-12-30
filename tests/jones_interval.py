"""Independent analytic intervals, inconsistent inputs and installed CLI."""
from math import cos, pi, isclose
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.jones_interval import solve

q = guide("jones_interval")["example"]
a = solve(**q)
assert a["sign"] == 1
assert isclose(a["interval"][0], .99e-25*cos(.3), rel_tol=1e-14)
assert isclose(a["interval"][1], 1.02e-25, rel_tol=1e-14)
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.jones_interval"],
                                         text=True, input=json.dumps(q))) == a

def run(**settings):
    return solve(**dict(q, **settings))

assert run(center_rad=pi/2)["sign"] == 0
assert run(values=[1, 1, -1, -1])["status"] == "incompatible"
assert run(values=[1, 1, -1, -1], parity="none")["status"] == "computed"
assert run(values=[1, 1, 2, 1], parity="none")["status"] == "incompatible"
assert run(quantity="net_W", parity="even", values=[3, 4, 3, 2],
           errors=[0]*4, half_width_rad=pi)["interval"] == [2, 4]

# Full phase range under |M±A| and |M±B| <= 1. The widest amplitude
# occurs at M=0, at an interior switch of both axis bounds.
out = run(values=[0]*4, errors=[1]*4, parity="none", half_width_rad=pi)
assert out["interval"] == [-2**.5, 2**.5]
for bad in (dict(parity="even"), dict(errors=[0,0,0,-1]), dict(half_width_rad=-1),
            dict(center_rad=float("nan")), dict(values=[True]*4)):
    try:
        run(**bad)
    except ValueError:
        continue
    raise AssertionError(bad)
