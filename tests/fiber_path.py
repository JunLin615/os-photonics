"""Open fiber branch tracking, phase, unit isolation and exact-frequency reuse."""
import cmath
from math import pi, sqrt, exp
from os_photonics.fiber_path import solve
from os_photonics import touchstone, port_receiver
from os_photonics.utilities import guide

case = guide("fiber_path")["example"]
cutoff = 2*pi*500*sqrt(1.8**2-1)/2.404825557695773
for branch, index in (("TE01", 1.19315234), ("TM01", 1.08240007)):
    r = solve(**dict(case, branch=branch, wavelengths_nm=[2200, cutoff, 1550, 600], alpha_power_m_inv=100))
    below, at, guided, outside = r["samples"]
    assert [x["status"] for x in r["samples"]] == ["below_cutoff", "cutoff_band", "guided", "solver_error"]
    assert all(x["through"] is None for x in [below, at, outside])
    expected = cmath.exp(2j*pi*index*10000/1550-.0005)
    assert abs(complex(*guided["through"])-expected) < 3e-7
    assert guided["mode"]["power_W"] == 1

table = dict(source="synthetic", samples=[[1450, 1.82, 0], [1650, 1.78, 0]])
a,b,c = solve(**dict(case, branch="HE11", polarization_rad=.7, n_core=table))["samples"]
assert b["n_core"] == 1.8 and b["dispersion"]["status"] == "computed"
assert a["n_core"] > b["n_core"] and c["through"] is None and "outside material" in c["error"]

def device(channels, plane):
    return dict(source="synthetic through", kind="synthetic", phase="exp(-iwt)",
                basis="orthogonal_power_waves", power_unit="W", channels=channels,
                reference_planes_nm=[plane]*2,
                text="# GHz S RI R 50\n135000 0 0 1 0 1 0 0 0\n193000 0 0 1 0 1 0 0 0\n")


devices = [device(["L", "a"], 0), device(["b", "R"], 10000)]
link = dict(case, alpha_power_m_inv=100)
del link["wavelengths_nm"]
frequencies = ["135e12", "193e12", "194e12"]
request = dict(components=devices, frequencies_Hz=frequencies,
               links=[dict(source="synthetic TE01", channels=["a","b"], fiber=link)])
report = touchstone.solve(**request)
assert report["solved"] == 1 and report["samples"][1]["missing_modes"][0]["reason"] == "below_cutoff"
assert report["samples"][0]["S"][1][0] == report["paths"][0]["samples"][0]["through"]
export = touchstone.export_snp(report)
assert touchstone.read_snp(**export)["samples"][0]["S"] == report["samples"][0]["S"]
result = port_receiver.solve(report=report, source="synthetic", channels=["L","R"],
                             phase="exp(-iwt)", power_unit="W", reference_planes_nm=[0,10000],
                             lines=[dict(frequency_Hz=f, incident=[[1,0],[0,0]]) for f in frequencies])
assert result["uncovered_incident_power"] == 2 and result["output_power"] is None
assert abs(result["covered_output_power"][1]-exp(-.001)) < 1e-12
for device in devices:
    device["power_unit"] = "W/m"
try:
    touchstone.solve(**request)
except touchstone.Unsupported:
    pass
else:
    raise AssertionError("accepted a line-power fiber port")
