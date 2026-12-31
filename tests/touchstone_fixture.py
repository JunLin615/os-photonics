"""Reflecting fixture de-embedding from complete sampled Touchstone records."""
import json
from pathlib import Path

from os_photonics.touchstone import solve, export_snp, read_snp

case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"touchstone"/"probe.json").read_text())
out = solve(**case)
table = out["tables"][0]
assert table["channels"] == ["device"] and table["reference_planes_nm"] == [0]
assert [s["status"] for s in table["samples"]] == ["unresolved_fixture", "missing_fixture", "solved"]
assert len(read_snp(**export_snp(out))["samples"]) == 1
row = table["samples"][-1]
assert abs(complex(*row["S"][0][0])-.5) < 1e-14
assert 0 < row["deembedding"]["S_error_frobenius_bound"] < .01
a = case["components"][0]
base = dict(kind="synthetic", basis="orthogonal_power_waves", phase="exp(-iwt)")
lead = dict(base, channels=["in", "out"], source="matched continuation", reference_planes_nm=[0, 0],
            text="# GHz S RI R 50\n"+"".join(f"{f} 0 0 1 0 1 0 0 0\n" for f in (193000,194000,195000)))
report = solve(components=[a, lead], links=[dict(source="splice", channels=["device","in"], through=[1,0])])
assert report["status"] == "partial" and report["solved"] == 1
assert abs(report["samples"][0]["outgoing"][0][0]-.5) < 1e-14
assert [x["uncalibrated"][0]["reason"] for x in report["uncovered"]] == ["unresolved_fixture", "missing_fixture"]

# Joint probe with F=U, G=U^T. Input record is U^T diag(.2,.8) U.
probe = dict(base, channels=["p","q","L","R"], reference_planes_nm=[0,0,10,10],
             source="synthetic joint fixture", absolute_error=0,
             text="""# GHz S RI R 50
193000 0 0 0 0 .8 0 .6 0
       0 0 0 0 -.6 0 .8 0
       .8 0 -.6 0 0 0 0 0
       .6 0 .8 0 0 0 0 0""")
record = dict(base, channels=["p","q"], reference_planes_nm=[0,0], source="synthetic instrument",
              text="# GHz S RI R 50\n193000 .416 0 .288 0 .288 0 .584 0",
              deembed=dict(absolute_error=.001, outward_sign=[-1,-1], coupled_fixture=probe))
recovered = read_snp(**export_snp(solve(components=[record])))
assert recovered["channels"] == ["L","R"]
for i, row in enumerate(recovered["samples"][0]["S"]):
    for j, z in enumerate(row):
        assert abs(complex(*z)-([.2,.8][i] if i == j else 0)) < 1e-14
for change in [dict(channels=["q","p","L","R"]), dict(reference_planes_nm=[0,1,10,10]), dict(power_unit="W")]:
    try:
        solve(components=[dict(record, deembed=dict(record["deembed"], coupled_fixture=dict(probe, **change)))])
    except ValueError:
        pass
    else:
        raise AssertionError(change)
