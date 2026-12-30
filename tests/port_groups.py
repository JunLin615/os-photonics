"""Constant calibrators and analytic intersections for independent detector groups."""
from os_photonics.port_groups import infer

form = dict(coefficients=[.5, .5, 0, 0], error=0)
base = dict(source="synthetic port groups", kind="synthetic", alpha=.05,
            objective=form, stationary=True, equal_duration=True,
            linear_poisson=True, unsaturated=True, segments=4)


def group(scale, dark, f, slope=0, response=form):
    return dict(dark=dark, full=dark+scale,
                signals=[dict(response, count=dark+round(scale*f), slope=slope)])


groups = [group(10**9, 130, .6), group(2*10**9, 700, .6)]
out = infer(**base, groups=groups)
# For 0<signal<1 the inferred ratio increases with signal count
# mean and decreases with both unit and dark means.
limits = [((s[0]-d[1])/(u[1]-d[1]), (s[1]-d[0])/(u[0]-d[0]))
          for d, u, s in out["mean_intervals"]]
for a, b in zip(out["interval"], [max(x for x, _ in limits), min(y for _, y in limits)]):
    assert abs(a-b) < 1e-13

constant = dict(coefficients=[.5, 0, 0, 0], error=.001)
for eta in (-1., -.75, 0., .132):
    data = [group(10**10, 100, .5*(1+c*eta), c, constant) for c in (.3, -.3)]
    result = infer(**base, groups=data, endpoints=True)
    assert result["status"] == "outer_bound"
    assert (result["samples"]["status"] == "witnessed") == (eta != .132)
    if eta == 0:
        assert result["midpoints"]["status"] == "unresolved"
    if eta == -.75:
        assert result["midpoints"]["status"] == "witnessed"
    if eta == -1:
        assert result["samples"]["lower"]["calibrations"][0]["eta"] == -1
    if eta == .132:
        data[1]["signals"][0]["slope"] = .3
        assert infer(**base, groups=data)["status"] == "incompatible"

assert infer(**base, groups=[group(1, 100, .5)])["status"] == "unresolved"
for bad in ([], [group(10**9, 0, .5, 1)], [group(10**9, 0, .5, -.2, dict(form, error=-1))]):
    try:
        infer(**base, groups=bad)
    except ValueError:
        continue
    raise AssertionError(bad)

from os_photonics.utilities import guide
import json
import subprocess
import sys

page = guide("port_groups")
request = page["example"]
assert json.loads(page["markdown"].split("```json")[1].split("```")[0]) == request
cmd = [sys.executable, "-I", "-m", "os_photonics"]
data = subprocess.check_output(cmd+["--python-example", "port_groups"])
assert json.loads(data) == request
actual = json.loads(subprocess.check_output(cmd[:-1]+["os_photonics.port_groups"], input=data))
assert actual == json.loads(json.dumps(infer(**request)))
assert actual["samples"]["status"] == "witnessed"

# F=(signal-dark)/(unit-dark) lies in [(.5-e)(1+c*eta),(.5+e)(1+c*eta)].
for c in (-.3, .3):
    g = group(10**10, 250, .5*(1+.132*c), c, constant)
    out = infer(**base, groups=[g], calibrate=True)
    (d, u, s), = out["mean_intervals"]
    f0 = (s[0]-d[1])/(u[1]-d[1])
    f1 = (s[1]-d[0])/(u[0]-d[0])
    endpoints = sorted([(f0/.501-1)/c, (f1/.499-1)/c])
    assert max(abs(x-y) for x, y in zip(endpoints, out["calibration_window"])) < 1e-14
    assert out["midpoints"]["status"] == "witnessed"
    g["signals"][0]["drift"] = .002
    wide = infer(**base, groups=[g], calibrate=True)
    assert wide["calibration_window"][0] < endpoints[0] < endpoints[1] < wide["calibration_window"][1]
assert infer(**base, groups=groups, calibrate=True)["calibration_window"] == [-1., 1.]
