"""Synthetic tilted stop. Compare each point with an untilted probe in lab axes."""
import json
from math import isclose
import subprocess
import sys

from os_photonics.aperture_path import solve
from os_photonics.finite_aperture import solve as probe
from os_photonics.utilities import guide
from os_photonics.study import record, replay

case = guide("aperture_path")["example"]
out = solve(**case)
assert out["status"] == "propagated"
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.aperture_path"],
                                         input=json.dumps(case), text=True)) == out
assert replay(record(dict(utility="aperture_path", arguments=case),
                     source="synthetic"), atol=0, rtol=0)["matches"]
first, last = out["steps"]
assert first["normal"] == [.6, 0, .8]
assert first["diagnostics"]["min_normal_gap_nm"] == 940
restart = solve(source=case["source"], frame=first["frame"], plane=first["plane"],
                steps=case["steps"][1:])
assert restart["steps"][0] == last


def fields(result, j, i):
    return [complex(*grid[j][i]) for grid in
            (result["plane"]["ex"], result["plane"]["ey"], result["ez_V_m"],
             *(result["H_A_m"][k] for k in "xyz"))]


for j in range(3):
    for i in range(3):
        lab = probe(source=case["source"], plane=case["plane"], origin_nm=[0,0],
                    target_origin_nm=[-80+i*80, -100+j*100], gap_nm=1060-i*60,
                    shape=[1,1], dx_nm=100, dy_nm=100, subcells=6)
        x,y,z,h,k,l = fields(lab, 0, 0)
        expected = [.8*x-.6*z, y, .6*x+.8*z, .8*h-.6*l, k, .6*h+.8*l]
        assert max(abs(a-b) for a,b in zip(fields(first, j, i), expected)) < 1e-14
        sx = (y*l.conjugate()-z*k.conjugate()).real/2
        assert isclose(.6*sx+.8*lab["flux_z_W_m2"][0][0], first["flux_z_W_m2"][j][i],
                       rel_tol=1e-12)

step = case["steps"][0]
# Turn sensor over around u. Its normal and integrated power reverse.
sensor = dict(shape=[1,1], center_nm=[100,100], pitch_nm=[200,200], samples_per_axis=3)
flipped = dict(step, frame=dict(step["frame"], v=[0,-1,0], origin_nm=[-80,100,1060]))
def watts(config):
    result = solve(**dict(case, steps=[dict(config, detector=sensor)]))
    return result["steps"][0]["detector"]["active_W"]
assert watts(step) > 0 and isclose(watts(step), -watts(flipped), rel_tol=1e-12)
scalar = dict(field=[[[2,0]]], dx_nm=200, dy_nm=200, wavelength_nm=500)
s = solve(**dict(case, plane=scalar, steps=[step]))
assert abs(complex(*s["steps"][0]["plane"]["field"][2][2])-x) < 1e-14
for invalid in (dict(step, frame=dict(step["frame"], v=[1,0,0])),
                dict(step, detector=dict(sensor, pitch_nm=[4000,200])),
                dict(step, dx_nm=1000)):
    try:
        solve(**dict(case, steps=[invalid]))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid orientation or back-side observation")
