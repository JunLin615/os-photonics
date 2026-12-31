"""Matrix-free detector against dense controls and reflection symmetry."""
import numpy as np
from os_photonics import open3d
from os_photonics.utilities import guide

obj = guide("open3d")["example"]
rec = dict(normal=[-1,0,0], irradiance_W_m2=1e6, columns=True,
           cells=[dict(ijk=ijk, n=[1.5,.15]) for ijk in
                  [[-1,0,0], [-2,-1,1], [-2,0,0], [-3,0,0], [-1,1,0]]])
case = dict(obj, receiver=rec, direction=[-.8,.6,0], polarization=[.6,.8,[0,1]],
            probes=[[0,0,-1]])
direct = open3d.detect(**case)
fast = open3d.detect(**case, backend="fft")
assert fast["column_ijk"] == [[-1,0,0],[-2,-1,1],[-1,1,0]]
assert len(fast["pixel_ijk"]) == 2
assert fast["linear_converged"]
np.testing.assert_allclose(fast["edge_E"], direct["edge_E"], atol=1e-9)
print("max edge component", abs(np.array(fast["edge_E"])-direct["edge_E"]).max())
for name in ("coarse", "fine"):
    a, b = fast[name], direct[name]
    assert set(a["linear_solves"]) == {"blank", "joint", "one_way", "bare"}
    for k in ("cell_absorption_nm2", "differential_nm2_sr"):
        np.testing.assert_allclose(a[k], b[k], atol=1e-8)
    np.testing.assert_allclose(a["receiver"]["total"]["Z0H"], b["receiver"]["total"]["Z0H"], atol=1e-9)
    for k, v in a["detection"].items():
        if k.endswith("_W"):
            np.testing.assert_allclose(v, b["detection"][k], atol=1e-18, rtol=1e-9)
    np.testing.assert_allclose(a["detection"]["blank_plane"]["pixel_W"],
                               b["detection"]["blank_plane"]["pixel_W"], atol=1e-18, rtol=1e-9)
stalled = open3d.detect(**case, backend="fft", max_iterations=1, rtol=100)
assert not stalled["linear_converged"] and stalled["status"] == "unresolved"

# Both cell and edge counts exceed dense limits. Mirror about y=0.
receiver = dict(rec, normal=[0,0,1], cells=[
    dict(ijk=[i,j,z], n=[1.5,.15]) for i in range(-4,4) for j in range(-4,5) for z in (2,3,4)])
large = open3d.detect(**obj, receiver=receiver, backend="fft")
assert len(large["edge_E"]) > 640 and large["linear_converged"]
assert not large["grid_refinement_verified"]
d = large["fine"]["detection"]
for key in ("received_W", "one_way_W"):
    columns = np.array(d["column_"+key]).reshape(8,9)
    np.testing.assert_allclose(columns.sum(), d[key], rtol=1e-12)
    np.testing.assert_allclose(columns, columns[:,::-1], rtol=1e-9, atol=1e-19)
print(len(large["edge_E"]), d["received_W"], large["max_change"], large["fine"]["linear_solves"])
try:
    open3d.detect(**obj, receiver=receiver)
except ValueError:
    pass
else:
    raise AssertionError("dense solve over budget")
