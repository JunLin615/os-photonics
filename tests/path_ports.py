"""Independent plane, attenuation, exact frequency and receiver checks."""
from math import exp
from os_photonics import path_ports, port_receiver, touchstone
from os_photonics.utilities import guide

base = guide("path_ports")["example"]
for model in ("slab", "vector", "fiber"):
    params = guide(model+"_path")["example"]
    del params["wavelengths_nm"]
    params.update(alpha_power_m_inv=250)
    case = dict(base, model=model, parameters=params, start_nm=-150,
                frequencies_Hz=["299792458000000.01", "135e12"])
    r = path_ports.solve(**case)
    unit = "W/m" if model == "slab" else "W"
    assert r["power_unit"] == unit
    assert r["samples"][0]["status"] == "solved", r
    for phase in ["exp(+iwt)", "exp(-iwt)"]:
        export = touchstone.export_s2p(r, phase=phase)
        rows = touchstone.read_s2p(**export)["samples"]
        assert len(rows) == r["solved"]
        for row, expected in zip(rows, [x for x in r["samples"] if x["S"]]):
            assert row["frequency_Hz"] == expected["frequency_Hz"]
            assert row["S"] == expected["S"]
    lines = [dict(frequency_Hz=f, incident=[[0,1],[2,0]]) for f in case["frequencies_Hz"]]
    result = port_receiver.solve(report=r, source="synthetic bidirectional",
                                 channels=case["channels"], reference_planes_nm=[-150,9850],
                                 phase="exp(-iwt)", power_unit=unit, lines=lines)
    for output, power in zip(result["lines"][0]["outgoing_power"], [4,1]):
        assert abs(output-power*exp(-.0025)) < 1e-13
    if model == "fiber":
        assert result["uncovered_incident_power"] == 5 and result["output_power"] is None

params = base["parameters"].copy()
del params["branch"]
names = ["HE11_x", "HE11_y", "TE01", "TM01"]
channels = [side+m for side in ("L", "R") for m in names]
multi = dict(base, parameters=dict(params, modes=names), channels=channels)
r = path_ports.solve(**multi)
assert r["solved"] == 1 and r["status"] == "partial"
assert r["samples"][1]["missing_modes"] == [dict(index=i, reason="below_cutoff") for i in (2,3)]
matrix = r["samples"][0]["S"]
assert touchstone.read_snp(**touchstone.export_snp(r))["samples"][0]["S"] == matrix
assert matrix[0][4] == matrix[1][5] and matrix[2][6] != matrix[3][7]
assert all(matrix[i][j] == [0,0] for i in range(8) for j in range(8) if abs(i-j) != 4)
drive = [[1,0],[0,1],[0,2],[3,0],[0,0],[0,0],[4,0],[0,0]]
result = port_receiver.solve(report=r, source="synthetic", channels=channels,
                             reference_planes_nm=[0]*4+[10000]*4, phase="exp(-iwt)", power_unit="W",
                             lines=[dict(frequency_Hz="193e12", incident=drive)])
assert all(abs(x-y)<1e-12 for x,y in zip(result["output_power"], [0,0,16,0,1,1,4,9]))
