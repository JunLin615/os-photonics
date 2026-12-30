"""Installed synthetic diagonal response, corrupt table and unsupported metadata."""
from copy import deepcopy
from os_photonics.utilities import guide
from os_photonics.jones_table import solve

request = guide("jones_table")["example"]
out = solve(**request)
if out["status"] == "computed":
    assert all(v["signed_gap"] == 0 for v in out["results"]["torque_Nm"]["endpoints"].values())
    lo, hi = out["results"]["axial_N"]["interval"]
    assert abs(lo+4e-21) <= 1.1e-28 and abs(hi-4e-21) <= 1.1e-28
else:
    assert out == dict(status="missing_dependency", package="numpy")
for key, value in (("radius_nm", -1), ("convention", "other"), ("budget_source", "")):
    table = dict(request["table"], **{key: value})
    try:
        solve(**dict(request, table=table))
    except ValueError:
        pass
    else:
        raise AssertionError(key)
bad = deepcopy(request)
bad["table"]["forms"]["net_W"][0][1] = [1, 0]
try:
    solve(**bad)
except ValueError:
    pass
else:
    raise AssertionError("non-Hermitian form")
