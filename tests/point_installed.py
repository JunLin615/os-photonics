"""Check the installed point guide both with NumPy and without it."""
from importlib.util import find_spec
from math import isclose
from os_photonics.cooling_points import solve
from os_photonics.utilities import guide

page = guide("cooling_points")
assert page["requires_python_packages"] == ["numpy"] and not page["requires_node"]
case = page["example"]
r = solve(**case)
if find_spec("numpy") is None:
    assert r == dict(status="missing_dependency", package="numpy", gates=[])
else:
    assert r["status"] == "computed" and len(r["gates"]) == 3
    assert isclose(r["energy_J"], 3e-12*(.4*6e-9+1.3*27e-9), rel_tol=1e-14)
    for record, (start, width) in zip(r["gates"], case["gates"]):
        assert record["start_s"] == [start, start+2e-9]
        assert record["duration_s"] == width
        assert min(record["rise_K"]) > max(record["tail_K"]) > 0
    steady = solve(**dict(case, history=None, offsets_s=None))
    assert steady["energy_J"] is None and steady["gates"][0]["start_s"] == [4e-9]*2
