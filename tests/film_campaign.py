"""Synthetic thermal graph, independent coherent Airy and two-round blind checks."""
from copy import deepcopy
import numpy as np
from os_photonics import film_campaign, film_array

job = film_campaign.example()
study = job["study"]
scan = study["exposures"]["scan"]
center = study["lots"]["A"]["center"]
hot = film_array.solve(**scan, **center)
for event, ref, clock in zip(job["rounds"], [.02j, .02], [120, 160]):
    u = clock/200
    current = 0.
    for step in hot["history"][:2]:
        delta = step["patches"]["left"]["temperature_K"][0]-300
        n = 2+.1j+(.003+.001j)*delta
        z = np.exp(2j*np.pi*n*90*.98*(1+.0001*delta)/600)
        r = (1-n)/(1+n)
        current += abs(.04*z*(1-r*r)/(1-r*r*z*z)+ref*(1+u*(-.02+.08j)))**2
    raw = (current+2e-6)/(1-.02*u)
    assert abs(raw-float(event["log"]["csv_text"].split(",")[-2])) < 1e-13
    print("Airy raw A", raw)

# Two independent axial thermal resistances, one shared lateral edge,
# one implicit storage step. One face insulated, one connected to bath.
case = deepcopy(center)
case["process"]["west"]["scale"] = .96
case["process"]["east"]["scale"] = 1.
hot = film_array.solve(**scan, **case)
t = np.array([.96, 1.])*90e-9
area = 1e-9
axial = area/(1/2e4+t/6)
capacity = area*t*2e6
edge = 200*2*t.prod()/t.sum()
prior = np.zeros(2)
for step in hot["history"]:
    power = np.array([p["slice_W"][0] for p in step["patches"].values()])
    storage = capacity/step["step_s"]
    matrix = np.diag(axial+storage)+edge*np.array([[1, -1], [-1, 1]])
    rise = np.linalg.solve(matrix, power+storage*prior)
    np.testing.assert_allclose(rise+300, [p["target_K"][0] for p in step["patches"].values()],
                               atol=2e-12, rtol=0)
    assert abs(edge*(rise[0]-rise[1])-step["edge_slice_W"][0][0]) < 1e-15
    assert abs(step["balance_W"]) < 1e-15
    prior = rise

answer = film_campaign.solve(**job)
report = answer["report"]
assert report["status"] == "conditional" and answer["spent"] == 3
assert [s["recommended"] for s in answer["history"]] == [["r1", "r2"], ["r2"], []]
assert [s["remaining"] for s in answer["history"]] == [3, 2, 0]
assert report["labels"][2] == ["reference", "drift"]
for (lo, hi), limit in zip(report["posterior"][:3], [.35, .2, .04]):
    assert -limit < lo < 0 < hi < limit
print("mean slope drift", report["posterior"][:3])

changed = deepcopy(job)
blind = next(r for r in changed["study"]["records"] if r["split"] == "blind")
blind["interval_A"] = [1., 2.]
other = film_campaign.solve(**changed)
assert other["report"]["bands"]["Ablind"]["check"] == "outside"
assert other["history"] == answer["history"]
for k in ("cells", "posterior"):
    assert other["report"][k] == report[k]

bad = deepcopy(job)
bad["study"]["records"][-1]["exposure"] = "part"
with np.testing.assert_raises_regex(ValueError, "blind"):
    film_campaign.solve(**bad)
