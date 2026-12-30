from os_photonics import solve, session

x = solve({"task": "examples"})["screens"]
with session() as run:
    r = run(x)["result"]
    assert r["z_nm"] == 225 and len(r["diagnostics"]["planes"]) == 2
    f = r["saved"][0]["field"][0]
    assert abs(complex(*f[0]) - (2+1j)/3) < 1e-12
    field = [[[-f[0][1], f[0][0]], *f[1:]]]
    expected = run(dict(task="waves", field=field, wavelength_nm=600,
                        dx_nm=200, dy_nm=200, z_nm=75))["result"]
    assert expected["field"] == r["field"]
    geometry = dict(task="screens", wavelength_nm=500, dx_nm=180, dy_nm=180)
    zero, one = [0, 0], [1, 0]
    swap = [[zero, one], [one, zero]]
    steps = [dict(gap_nm=125, jones=[[swap]]), dict(gap_nm=125)]
    v = dict(geometry, ex=[[one]], ey=[[zero]], steps=steps)
    out = run(v)["result"]
    assert abs(complex(*out["ey"][0][0]) + 1) < 1e-12 and out["ex"][0][0] == zero
    modes = [dict(weight=w, ex=[[one]], ey=[[zero]]) for w in [0.25, 0.75]]
    c = run(dict(geometry, task="coherence", method="screens", modes=modes, steps=steps))["result"]
    assert abs(c["intensity"][0]-1) < 1e-12
    for bad in [dict(x, steps=steps), dict(v, steps=[dict(gap_nm=1, mask=[])]),
                dict(v, steps=[dict(gap_nm=-1)]), dict(v, steps=[dict(gap_nm=1, lens=0)])]:
        try:
            run(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
