"""Replay synthetic readings through both installed interfaces."""
import json
import subprocess
import sys
from os_photonics import solve

case = solve({"task": "examples"})["lineref"]


def reading(A, x, q):
    # Independent forward model in mW, after dark subtraction.
    powers = dict(R=.1*A, S=q*A*(.8-.6*x), M=A*(.15-.1*x))
    return dict(case, **{k: dict(case[k], net_mW=v) for k, v in powers.items()})


a, b, color, sample = [reading(*p) for p in
                        [(1, .5, 1), (.8, .5, 1), (1, .6, 1), (1, .5, .88)]]
for row in (a, b):
    assert abs(row["S"]["net_mW"]/row["R"]["net_mW"] - 5) < 1e-12
for row in (color, sample):
    assert abs(row["S"]["net_mW"] - .44) < 1e-12
    assert row["R"]["net_mW"] == .1

bad = {
    "single_reference": {k: v for k, v in color.items() if k != "M"},
    "saturation": dict(color, S=dict(color["S"], saturated=True)),
    "proportional": dict(sample, M=dict(sample["M"], response=[.1, .1])),
    "spectral_support": dict(color, lines_nm=[500, 630, 720]),
    "low_reference": dict(color, R=dict(color["R"], net_mW=.0055)),
    "timing": dict(color, M=dict(color["M"], window_s=[.01, 1.01])),
}
requests = [a, b, color, sample, *bad.values()]
batch = solve(requests)
cli = subprocess.check_output([sys.executable, "-m", "os_photonics"],
                              input=json.dumps(requests), text=True)
assert json.loads(cli) == batch
rows = [entry["result"] for entry in batch]
for row, reason in zip(rows[4:], bad):
    assert row["status"] == "unresolved" and row["reason"] == reason and "q" not in row
for row, (x, q) in zip(rows, [(.5, 1), (.5, 1), (.6, 1), (.5, .88)]):
    assert row["x"][0] <= x <= row["x"][1]
    assert row["q"][0] <= q <= row["q"][1]
    print(json.dumps(row))
for key in ("x", "q"):
    assert rows[2][key][0] > rows[3][key][1]
