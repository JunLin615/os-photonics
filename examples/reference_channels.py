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


# Replace synthetic monitor coefficients with a model of a finite source cone.
def monitor(thickness):
    model = solve(dict(task="rayleighband", source="synthetic",
                       device=dict(period_nm=180, thickness_nm=thickness,
                                   fill=1, ridge_n=2.5, groove_n=1,
                                   incident_n=1, substrate_n=1),
                       lines=[[500, 1], [630, 1]], divergence=dict(half_angle_deg=4),
                       cone=dict(axis=[0, 0, 1], na=.2), panels=2))["result"]
    assert model["status"] == "sampled"
    return [.2*line["collected"] for line in model["by_line"]]


def compare(thickness, error):
    response = monitor(thickness)
    cases = []
    for x, row in ((.6, color), (.5, sample)):
        value = x*response[0] + (1-x)*response[1]
        cases.append(dict(row, M=dict(row["M"], response=response, net_mW=value,
                                      response_error=[error, error])))
    first, second = [r["result"]["q"] for r in solve(cases)]
    print(json.dumps(dict(filter_nm=thickness, coefficients=response,
                          error=error, color_q=first, sample_q=second)))
    return first[0] > second[1]


assert not compare(100, 0)
assert compare(200, 0)
assert not compare(200, .005)


wide = []
for row in (color, sample):
    wide.append(dict(row, **{k: dict(row[k], error_mW=.002) for k in ("R", "S", "M")}))
left, right = [entry["result"] for entry in solve(wide)]
assert left["q"][0] <= right["q"][1]
assert left["joint"]["q"][0] > right["joint"]["q"][1]
print(json.dumps(dict(joint_color=left["joint"]["q"], joint_sample=right["joint"]["q"])))


# Synthetic mean counts from matching 10 ms light and dark frames.
counts = dict(color)
for name, value in (("S", 4520), ("M", 1020), ("R", 1120)):
    counts[name] = dict(response=color[name]["response"], window_s=[0, .01],
                        saturated=False, counts=dict(raw_e=value, dark_e=120,
                        raw_error_e=8, dark_error_e=2, limit_e=5000, gain_e_per_mJ=1e6))
converted = solve(counts)["result"]
assert abs(converted["calibrated"]["S"]["net_mW"] - .44) < 1e-12
assert abs(converted["joint"]["q"][0] - rows[2]["joint"]["q"][0]) < 1e-12
counts["S"]["counts"]["limit_e"] = 4500
assert solve(counts)["result"]["reason"] == "saturation"


# Deliberately misdeclare the support to exercise a blind validation channel.
for extra in (.4, .15):
    monitor_value = .45*.2 + .45*.1 + .1*extra
    witness = dict(a["M"], response=[.2, .1], net_mW=monitor_value)
    output = solve(dict(a, witness=witness))["result"]
    print(json.dumps(dict(third_response=extra, witness=output["witness"])))
    if extra == .4:
        assert output["reason"] == "witness_mismatch" and "q" not in output
        assert abs(output["witness"]["gap_mW"] - .0205) < 1e-12
    else:
        assert output["witness"]["gap_mW"] == 0
