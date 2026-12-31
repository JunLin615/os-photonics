"""Installed .s2p import, phase, nonreciprocal ordering and feedback controls."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from os_photonics.touchstone import export_s2p, read_s2p, solve, Unsupported
from math import pi
from tempfile import TemporaryDirectory
from os_photonics.utilities import guide

example = guide("touchstone")["example"]
out = solve(**example)
assert out["status"] == "partial" and out["solved"] == 1
assert out["uncovered"] == [dict(frequency_Hz="194000000000000", missing_channels=[["b", "R"]])]
assert abs(complex(*out["samples"][0]["S"][1][0])-.4j) < 1e-14
assert solve(components=example["components"])["status"] == "imported"
a, b = example["components"]
assert solve(components=[a, dict(b, text=b["text"].replace("193000000", "192000000"))],
             links=example["links"])["status"] == "uncovered"
data = b'! synthetic\r\n# hZ S Db R 50\r\n1.93e14 -20 0 0 90 -6 180 -40 -90 ! comment\r\n'
table = read_s2p(**dict(a, text=data))
assert table["sha256"] == hashlib.sha256(data).hexdigest()
s = table["samples"][0]["S"]
assert abs(complex(*s[1][0])+1j) < 1e-14
assert abs(complex(*s[0][1])+10**(-.3)) < 1e-14
assert abs(complex(*s[1][1])-.01j) < 1e-14
for text in ["# GHz Z RI R 50", "[Version] 2.0", "# GHz S MA R 50\n1 2 3 4 5"]:
    try:
        read_s2p(**dict(a, text=text))
    except Unsupported:
        continue
    raise AssertionError(text)
for text in ["# GHz S RI R 50\n1 0 0 1 0 1 0 0 NaN", a["text"]+"\n193000 0 0 1 0 1 0 0 0"]:
    try:
        read_s2p(**dict(a, text=text))
    except ValueError:
        continue
    raise AssertionError(text)
try:
    solve(**dict(example, components=[a, dict(b, text=b["text"].replace("50", "75"))]))
except Unsupported:
    pass
else:
    raise AssertionError("mixed reference resistance")
root = Path(__file__).resolve().parents[1]/"examples"/"touchstone"
run = subprocess.run([sys.executable, "-I", "-m", "os_photonics.touchstone",
                      root/"input.s2p", root/"filter.s2p"], input=(root/"splice.json").read_text(),
                     text=True, capture_output=True, check=True)
report = json.loads(run.stdout)
assert report["status"] == "partial" and report["solved"] == 2
for row, r in zip(report["samples"], (-.3, .3)):
    assert abs(complex(*row["outgoing"][1])-.48j/(1-.2*r)) < 1e-14
    assert abs(complex(*row["S"][0][1])-.42j/(1-.2*r)) < 1e-14
    assert abs(row["balance_error_W_m"]) < 1e-14

# A quarter wave at the splice reverses the sign of the round-trip return.
request = json.loads((root/"splice.json").read_text())
for c, name in zip(request["components"], ["input", "filter"]):
    c["text"] = (root/(name+".s2p")).read_text()
first = request["components"][0]
first["shift"] = dict(propagation_source="synthetic matched path",
                      target_planes_nm=[0, 2250], outward_sign=[-1, 1],
                      absolute_error=.001, samples=[
                          dict(frequency_Hz="193e12", beta_rad_m=[2*pi*1e6]*2),
                          dict(frequency_Hz="194e12", beta_rad_m=[2*pi*1e6]*2)])
request["frequencies_Hz"] = ["1.93e14", "194e12", "195e12", "196e12"]
report = solve(**request)
assert report["status"] == "partial" and report["solved"] == 1
assert report["uncovered"][0]["missing_channels"] == [["L", "a"], ["b", "R"]]
assert report["uncovered"][1]["missing_propagation"] == [["L", "a"]]
assert report["tables"][0]["samples"][0]["S"] is None
moved = report["tables"][0]["samples"][-1]
assert moved["input_S"][1][1] == [.2, 0] and moved["absolute_error_bounds"][1][1] == .001
assert abs(complex(*moved["S"][1][1])+.2) < 1e-14
assert abs(complex(*report["samples"][0]["S"][1][0])+.48/1.06) < 1e-14
for phase in ("exp(+iwt)", "exp(-iwt)"):
    saved = export_s2p(report, phase=phase)
    table = read_s2p(**saved)
    assert table["reference_planes_nm"] == [0, 5000]
    assert len(table["samples"]) == 1
    assert table["samples"][0]["S"] == report["samples"][0]["S"]
single = solve(components=[dict(a, text="# Hz S RI R 50.125\n193000000000000.125 0 0 1 0 .5 0 0 0")])
roundtrip = read_s2p(**export_s2p(single))
assert roundtrip["samples"][0]["frequency_Hz"] == "1544000000000001/8"
assert roundtrip["reference_ohm"] == "401/8"
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"new.s2p"
    args = [sys.executable, "-I", "-m", "os_photonics.touchstone", "--export", path]
    run = subprocess.run(args, input=json.dumps(request), text=True, capture_output=True, check=True)
    saved = json.loads(run.stdout)["export"]
    assert read_s2p(text=path.read_bytes(), **saved)["samples"][0]["S"] == report["samples"][0]["S"]
    contents = path.read_bytes()
    run = subprocess.run(args, input=json.dumps(example), text=True, capture_output=True)
    assert run.returncode != 0 and contents == path.read_bytes()
