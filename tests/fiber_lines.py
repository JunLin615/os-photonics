"""Mixed projection, out-of-order frequencies, cutoffs and dark spectra."""
from os_photonics import fiber_lines, touchstone
from os_photonics.utilities import guide
from os_photonics.study import record, replay

case = guide("fiber_lines")["example"]
study = record(dict(utility="fiber_lines", arguments=case), source="synthetic")
r = study["result"]
assert r["planes"] is None and r["output_W"] is None and r["missing_Hz"] == ["135e12"]
assert r["covered_output_W"] == r["lines"][1]["receiver"]["output_power"]
assert replay(study, atol=0, rtol=0)["matches"]
case["parameters"]["modes"] = ["HE11_x","HE11_y"]
r = fiber_lines.solve(**case)
assert r["status"] == "solved"
assert r["output_W"][2] == sum(line["receiver"]["output_power"][2] for line in r["lines"])
assert r["planes"][0]["flux_z_W_m2"][0] == sum(line["planes"][0]["samples"][0]["flux_z_W_m2"]
                                             for line in r["lines"])
samples = touchstone.read_snp(**touchstone.export_snp(r["report"]))["samples"]
assert [s["S"] for s in samples] == [s["S"] for s in r["report"]["samples"]]
for line in case["lines"]:
    line["left"] = "dark"
assert fiber_lines.solve(**case)["output_W"] == [0]*4
case["lines"][0]["frequency_Hz"] = "193000000000000"
try:
    fiber_lines.solve(**case)
except ValueError as error:
    assert "coherent" in str(error)
else:
    raise AssertionError("accepted duplicate frequency")
