from os_photonics.passive_ports import solve

e = [[1., 0.], [0., 0.]]
f = e[::-1]
q = dict(task="portfit", phase="exp(-iwt)", wave_unit="sqrt(W/m)", wavelength_nm=1550,
         channels=["a", "b"], reference_planes_nm=[0, 0],
         trials=[dict(incident=e, outgoing=[[.6, 0], [0, 0]])],
         holdout=[dict(incident=f, outgoing=[[.8, 0], [0, 0]]),
                  dict(incident=[[0, 0], [0, 1]], outgoing=[[0, -.8], [0, 0]])])
a = [e, [[0, -1], [0, 0]]]
r = solve(request=q, analyzers=a)
assert r["bounds"] == [0, 0] and r["holdout"] == "incompatible"
for row, w in zip(q["holdout"], a):
    out = solve(request=dict(q, holdout=[row]), analyzers=[w])
    assert out["holdout"] == "consistent" and out["bounds"] == [-.8, .8]
q["trials"].append(dict(incident=f, outgoing=f))
assert solve(request=q, analyzers=a)["bounds"] == [0., 0.]
q["trials"][1]["outgoing"] = e
assert solve(request=q, analyzers=a)["status"] == "incompatible"
q["trials"][0]["sigma"] = .1
try:
    solve(request=q, analyzers=a)
except ValueError:
    pass
else:
    raise AssertionError("sigma treated as exact")
