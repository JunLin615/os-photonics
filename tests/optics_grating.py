"""Native TE/TM tables and incomplete evidence."""
from copy import deepcopy
from os_photonics import order_bank, optics_grating

bank = order_bank.solve(source="synthetic", solver="rcwa", harmonics=[2, 3], tolerance=.01,
                       geometry=dict(period_nm=400, layers=[dict(thickness_nm=30, segments=[[400,"a"]])]),
                       nodes=[dict(wavelength_nm=w, angle_deg=a, materials={"a":1.5})
                              for w in [620, 520] for a in [20, 0]])
r = optics_grating.convert(bank, side="R")["response"]
assert r["interpolation"] == "points_only"
assert r["aoi_deg"] == [0, 20] and r["wavelength_nm"] == [520, 620]
for pol in ["te", "tm"]:
    values = r["efficiency_"+pol]
    assert len(values) == 4*len(r["orders"])
    assert values[-4] > values[-2] and values[-4] > 0

for change in ("unresolved", "missing", "grid", "angle", "coupled", "substrate"):
    copy = deepcopy(bank)
    row = copy["nodes"][0]
    if change == "unresolved":
        row["status"] = change
    elif change == "missing":
        row["orders"].pop()
    elif change == "grid":
        copy["nodes"].pop()
    elif change == "angle":
        row["input"]["angle_deg"] = -5
    elif change == "coupled":
        row["orders"][-1]["jones"][1][0] = [.1, 0]
    else:
        row["input"]["substrate_n"] = 1.5
    try:
        optics_grating.convert(copy, side="T")
    except ValueError:
        continue
    raise AssertionError(change)

# Compare the layer integration to the separate film solver, and refuse
# incomplete or inconsistent absorption evidence without affecting convert.
from os_photonics import solve
bank = order_bank.solve(source="synthetic lossy",include_layer_absorption=True,solver="rcwa",harmonics=[2,3],tolerance=.001,
    geometry=dict(period_nm=400,layers=[dict(thickness_nm=60,segments=[[400,"a"]]),
                                       dict(thickness_nm=25,segments=[[400,"b"]])]),
    nodes=[dict(wavelength_nm=625,angle_deg=22,materials={"a":[1.7,.05],"b":[1.3,.02]})])
data = optics_grating.budgets(bank,balance_atol=1e-12)
for pol in "sp":
    ref = solve(dict(task="film",wavelength_nm=625,angle_deg=22,polarization=pol,substrate_n=1,
                     layers=[dict(n=[1.7,.05],thickness_nm=60),dict(n=[1.3,.02],thickness_nm=25)]))["result"]
    for key in "RTA":
        assert abs(data["nodes"][0][pol][key]-ref[key])<1e-12
for loss in (None,{"s":[.01,.02],"p":[.02,.03]}):
    damaged = deepcopy(bank)
    damaged["nodes"][0].pop("layer_absorption")
    if loss:
        damaged["nodes"][0]["layer_absorption"] = loss
    optics_grating.convert(damaged,side="R")
    try:
        optics_grating.budgets(damaged,balance_atol=1e-12)
    except ValueError:
        continue
    raise AssertionError(loss)
