"""An active source on each second fine lattice site, with dark gaps."""
from os_photonics.aperture_path import solve

frame = dict(origin_nm=[0,0,0],u=[1,0,0],v=[0,1,0])
target = dict(frame=dict(frame,origin_nm=[0,0,700]),shape=[2,2],dx_nm=130,dy_nm=130,subcells=3)
def read(plane):
    return solve(source="synthetic",plane=plane,frame=frame,steps=[target])["steps"][0]
plane = dict(dx_nm=200,dy_nm=200,active_nm=[100,100],wavelength_nm=532,field_unit_v_m=1,
             ex=[[[1,0],[0,1]],[[2,0],[0,.5]]],ey=[[[0,1],[0,0]],[[0,0],[1,0]]])
fine = dict(plane,dx_nm=100,dy_nm=100)
del fine["active_nm"]
for k in ("ex","ey"):
    fine[k] = [[plane[k][j//2][i//2] if not (j%2 or i%2) else [0,0]
                for i in range(3)] for j in range(3)]
coarse,expanded = read(plane),read(fine)
for k in ("ex","ey"):
    for a,b in zip(coarse["plane"][k],expanded["plane"][k]):
        assert max(abs(complex(*x)-complex(*y)) for x,y in zip(a,b))<1e-14
try:
    read(dict(plane,active_nm=[201,100]))
except ValueError as e:
    assert "active" in str(e)
else:
    raise AssertionError("overlapping emitters")
