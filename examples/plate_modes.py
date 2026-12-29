"""Finite-beam replay of the frozen synthetic dichroic from multiangle.py."""
import json
import sys
from os_photonics import solve

with open(sys.argv[1], encoding="utf8") as handle:
    envelope = json.load(handle)
assert envelope["schema"] == "os-photonics/receiver-envelope/1"
base = envelope["stack"]
assert len(base["layers"]) == 36 and len(base["back_layers"]) == 1

# Only reuse the nominal stack. This calculation replaces the source
# and detector and does not inherit the receiver envelope guarantees.
cases = []
for wavelength, pol in [(532, "p"), (532, "s"), (575, "p"), (575, "s"), (780, "s")]:
    for rear in ([], base["back_layers"]):
        stack = dict(base, angle_deg=45, wavelength_nm=wavelength,
                     polarization=pol, coherence=1, back_layers=rear)
        cases.append(dict(task="walkoff", source=envelope["source"], stack=stack,
                          waist_nm=300000, angular_samples=128))

rows = [item["result"] for item in solve(cases)]
for request, row in zip(cases, rows):
    stack = request["stack"]
    angular = row["angular"]
    assert row["status"] == "sampled" and angular["change"] < 1e-8
    assert abs(angular["R"] + angular["T"] - 1) < 1e-9
    assert angular["matched_T"] <= angular["T"] + 1e-12
    print(json.dumps(dict(plate_line_nm=stack["wavelength_nm"], pol=stack["polarization"],
                          rear=bool(stack["back_layers"]), plane=row["plane"]["T"],
                          total=angular["T"], matched=angular["matched_T"])))

bare, coated = rows[:2]
assert coated["plane"]["T"] < .8*bare["plane"]["T"]
assert coated["angular"]["matched_T"] > 1.005*bare["angular"]["matched_T"]
assert rows[5]["angular"]["matched_T"] > .98
assert rows[7]["angular"]["matched_T"] < .011
assert rows[9]["angular"]["matched_T"] > rows[8]["angular"]["matched_T"] + .04


# Keep the receiver at its nominal placement while varying the glass.
bands = [r["result"] for r in solve([dict(case, thickness_radius_nm=1000)
                                      for case in cases[:2]])]
bounded = [r["transmission"]["bounds"] for r in bands]
assert all(r["status"] == "sampled" for r in bands)
angular_bands = [r["angular"]["matched_T_band"] for r in bands]
print(json.dumps(dict(angular_bands=angular_bands)))
assert angular_bands[0][1] < angular_bands[1][0]
print(json.dumps(dict(plate_radius_nm=1000, transmission=bounded)))
assert bounded[0]["coupled"][1] < bounded[1]["coupled"][0]
assert bounded[0]["total"][1] > bounded[1]["total"][0]
assert bounded[1]["total"][1] > bounded[0]["total"][0]
shifted = []
for case, row in zip(cases[:2], rows[:2]):
    changed = dict(case["stack"], substrate_thickness_nm=1000050)
    shifted.append(dict(case, stack=changed, transmission_x_nm=row["step_nm"]/2))
left, right = [entry["result"] for entry in solve(shifted)]
assert left["plane"]["T"] < right["plane"]["T"]
assert left["angular"]["matched_T"] < right["angular"]["matched_T"]
