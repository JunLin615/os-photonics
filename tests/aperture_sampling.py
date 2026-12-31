from copy import deepcopy
import json
from math import isclose
import subprocess
import sys

from os_photonics.aperture_sampling import solve
from os_photonics.aperture_path import solve as propagate
from os_photonics.utilities import guide

case = guide("aperture_sampling")["example"]
report = solve(**case)
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.aperture_sampling"],
                                         input=json.dumps(case), text=True)) == report
assert report["status"] == "compared"
assert report["quadrature_change"]["active_change_W"] < 0 < report["resampling_change"]["active_change_W"]
case["steps"][1]["mask"] = [[[1,0],[0,0],[0,1]]]*3
case["steps"][0]["detector"] = dict(shape=[1,1], center_nm=[100,100], pitch_nm=[10,10],
                                    samples_per_axis=1)
saved = deepcopy(case)
result = solve(**case)
assert case == saved
stop = result["split_geometry"]
assert stop["shape"] == [6,6] and stop["frame"]["origin_nm"] == [-100,-125,1075]
assert stop["detector"]["center_nm"] == [125,125]
# Repeat the original incident samples onto finer cells. The exact same
# emitting subcell centers should now recover the dense quadrature result.
field = propagate(**{k:v for k,v in case.items() if k != "stop_index"})["steps"][0]["plane"]
def expand(grid):
    return [[v for v in row for _ in range(2)] for row in grid for _ in range(2)]
fine = dict(field, dx_nm=50, dy_nm=50, ex=expand(field["ex"]), ey=expand(field["ey"]))
step = case["steps"][1]
direct = propagate(plane=fine, frame=stop["frame"], source="synthetic constant cells",
                   steps=[dict(step, mask=expand(step["mask"]))])["steps"][0]
assert isclose(direct["detector"]["active_W"], result["dense_quadrature"]["detector"]["active_W"],
               rel_tol=1e-12)
assert direct["detector"]["active_W"] != result["split_stop"]["detector"]["active_W"]
