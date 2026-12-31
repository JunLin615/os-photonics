"""Synthetic half-wave columns and common-plane padding."""
from os_photonics import session

plate = dict(n_o=1, n_e=dict(source="synthetic", samples=[[550,2,0],[650,2,0]]),
             axis=[1,1,0], thickness_nm=300)
pattern = dict(stacks=[[], [plate]], labels=[[0,1]])
case = dict(task="screens", wavelength_nm=600, dx_nm=200, dy_nm=200,
            ex=[[[1,0],[1,0]]], ey=[[[0,0],[0,0]]],
            steps=[dict(gap_nm=0, crystal_map=pattern)])
with session() as run:
    out = run(case)["result"]
    assert out["z_nm"] == 300
    assert abs(complex(*out["ex"][0][0])+1) < 1e-12
    assert abs(complex(*out["ey"][0][0])) < 1e-12
    assert abs(complex(*out["ey"][0][1])-1) < 1e-12
    assert abs(complex(*out["ex"][0][1])) < 1e-12
    cols = out["diagnostics"]["planes"][0]["crystal_map"]["columns"]
    assert cols[0]["padding_nm"] == 300 and abs(cols[1]["T"][0]-1) < 1e-12
    for bad in (dict(case,wavelength_nm=700), dict(case, steps=[dict(case["steps"][0], jones=[])]),
                dict(case, ex=None)):
        try:
            run(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
