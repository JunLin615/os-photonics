"""Installed field alignment before nominal shift, circuit and export."""
from math import pi
from pathlib import Path
from runpy import run_path

from os_photonics.touchstone import export_snp, read_snp, solve, Unsupported

case = run_path(str(Path(__file__).resolve().parents[1]/"examples"/"touchstone"/"tracked.py"))["example"]()
out = solve(**case)
assert out["status"] == "partial" and out["solved"] == 1
assert [r["untracked"][0]["reason"] for r in out["uncovered"]] == ["unresolved", "missing_fields"]
table = out["tables"][0]
assert table["samples"][1]["alignment"]["matches"][0]["status"] == "index_cluster"
assert table["samples"][0]["alignment"]["matches"][0]["target_index"] == 1
assert table["samples"][0]["raw_S"][0][0] == [.5, 0]
row = out["samples"][0]
assert row["internal"][0]["incident_W"] == 4 and row["balance_error_W"] == 0
assert row["outgoing"][1] == [-1, 0] and row["component_deficits_W"] == [3, 0]
saved = read_snp(**export_snp(out))
assert saved["power_unit"] == "W" and saved["channels"] == ["x", "out"]
assert len(saved["samples"]) == 1
assert saved["samples"][0]["S"][1][1] == [-.5, 0]

device, lead = case["components"]
device["shift"] = dict(target_planes_nm=[250, 250], outward_sign=[1, 1],
                       beta_rad_m=[pi*1e6, 2*pi*1e6], propagation_source="synthetic paths")
shifted = solve(**case)
assert abs(complex(*shifted["samples"][0]["S"][1][1])-.5) < 1e-14
assert abs(complex(*shifted["samples"][0]["S"][0][0])+.25j) < 1e-14
for bad in [dict(case, components=[device, dict(lead, power_unit="W/m")]),
            dict(case, links=[dict(source="slab", channels=["y", "in"], slab={})]),
            dict(case, components=[dict(device, power_unit="W/m"), lead])]:
    try:
        solve(**bad)
    except Unsupported:
        pass
    else:
        raise AssertionError("mismatched power basis")
