from os_photonics import session

material = dict(source="synthetic", samples=[[450, 2, 0], [550, 2, 0]])
stacks = [[], [dict(n=material, thickness_nm=125)]]
case = dict(task="screens", field=[[[1, 0], [1, 0]]], wavelength_nm=500,
            dx_nm=200, dy_nm=200, steps=[dict(gap_nm=0, film_map=dict(
                stacks=stacks, labels=[[0, 1]]))])
with session() as run:
    r = run(case)["result"]
    assert r["z_nm"] == 125
    a, b = r["field"][0]
    assert abs(complex(*a)-1j) < 1e-12 and abs(complex(*b)+1) < 1e-12
    cols = r["diagnostics"]["planes"][0]["film_map"]["columns"]
    assert cols[0]["padding_nm"] == 125 and abs(cols[1]["T"]-1) < 1e-12
    r = run(dict(case, n=1.5))["result"]
    assert abs(complex(*r["field"][0][0]) - complex(-1, 1)/2**0.5) < 1e-12
    for bad in [dict(case, wavelength_nm=600),
                dict(case, steps=[dict(gap_nm=0, film_map=dict(stacks=stacks, labels=[[1, 2]]))]),
                dict(case, steps=[dict(case["steps"][0], mask=case["field"])])]:
        try:
            run(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
