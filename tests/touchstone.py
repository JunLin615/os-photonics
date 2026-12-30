"""Installed .s2p import, phase, nonreciprocal ordering and feedback controls."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from os_photonics.touchstone import read_s2p, solve, Unsupported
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
