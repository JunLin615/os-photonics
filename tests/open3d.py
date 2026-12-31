"""Open lattice vs independent Galerkin volume integral and exact invariances."""
import math
import numpy as np

from os_photonics import open3d, solve
from os_photonics.utilities import guide

example = guide("open3d")["example"]
for polarization in ([1, 0, 0], [0, 1, 0]):
    previous = [float("inf")]*2
    for m in (1, 2, 3):
        cells = [dict(ijk=[i//(m*m), i//m%m, i%m], n=[1.8, .02]) for i in range(2*m**3)]
        obj = dict(cells=cells, pitch_nm=40/m, wavelength_nm=532, polarization=polarization)
        ref = solve(dict(task="cubewave", **obj))["result"]
        result = open3d.solve(**obj, source="synthetic rod", nodes=16*m)
        a = result["fine"]
        print(polarization, m, result["status"], result["max_change"], ref["status"],
              a["scattering_nm2"], ref["scattering_nm2"], a["absorption_nm2"], ref["absorption_nm2"])
        assert not result["grid_refinement_verified"]
        assert abs(a["balance_nm2"]) < .01
        errors = [abs(a[k]-ref[k]) for k in ("scattering_nm2", "absorption_nm2")]
        assert all(x < y for x, y in zip(errors, previous))
        previous = errors

# Oblique incidence, helicity, registered translation and a lossless adjacent material.
s = math.sqrt(.5)
obj = dict(example, direction=[s, s, 0], polarization=[s, -s, [0, 1]],
           cells=[dict(ijk=[0,0,0], n=1.3), dict(ijk=[1,1,-1], n=[1.4,.09])])
a = open3d.solve(**obj)
b = open3d.solve(**dict(obj, cells=[dict(c, ijk=[x+2 for x in c["ijk"]]) for c in obj["cells"]]))
assert a["fine"]["cell_absorption_nm2"] == [0, a["fine"]["absorption_nm2"]]
assert abs(a["fine"]["balance_nm2"]) < 1e-6
np.testing.assert_allclose(b["fine"]["differential_nm2_sr"], a["fine"]["differential_nm2_sr"])
def field(r):
    z = np.array(r["edge_E"])
    return z[:,0]+1j*z[:,1]
np.testing.assert_allclose(field(b), field(a)*np.exp(2j*sum(a["phase_step_rad"])), atol=1e-12)
assert open3d.solve(**dict(obj, rtol=1e-14))["status"] == "unresolved"
empty = open3d.solve(**dict(example, cells=[dict(ijk=[0,0,0], n=1)]))
assert all(empty["fine"][k] == 0 for k in ("scattering_nm2", "absorption_nm2", "extinction_nm2"))
for bad in (dict(polarization=[0,0,1]), dict(cells=example["cells"]*2),
            dict(cells=[dict(ijk=[0,0,1], n=[1,-.01])]), dict(pitch_nm=150)):
    try:
        open3d.solve(**dict(example, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
