"""Independent rotations, repeated paints, clipping and matched pulse solves."""
import numpy as np
from os_photonics import yee_current, yee_geometry

case = yee_current.example()
grid = {key:case[key] for key in ("shape","pitch_nm")}
pole = dict(omega_rad_s=3e15,gamma_s_inv=5e14,delta_epsilon=.4)
m = dict(source="synthetic crystal",valid_nm=[500,700],epsilon_r=np.diag([5,1,2]).tolist(),
         sigma_S_m=np.diag([4000,0,1000]).tolist(),lorentz=[pole])
c = 2**-.5
axes = [[c,-c,0],[c,c,0],[0,0,1]]
a = dict(material="m",kind="box",center_nm=[75,75,175],size_nm=[50]*3,material_rotation=axes)
b = dict(a,center_nm=[87.5,75,175],size_nm=[50,25,50],rotation=[[0,-1,0],[1,0,0],[0,0,1]])
void = dict(kind="box",center_nm=[93.75,75,175],size_nm=[12.5,50,50],material=None)
materials = dict(m=m,unused=dict(m,valid_nm=[800,850]))
g = yee_geometry.tensors(**grid,materials=materials,regions=[a,b,void],samples=4)
assert g["valid_nm"]==[500,700] and g["fractions"]==[dict(m=.75)]
assert g["volume_nm3"]==dict(m=93750.,unused=0.)
cell, = g["cells"]
# Half +45, a quarter +135, and one quarter vacuum.
np.testing.assert_allclose(cell["epsilon_r"],[[2.5,.5,0],[.5,2.5,0],[0,0,1.75]])
np.testing.assert_allclose(cell["sigma_S_m"],[[1500,500,0],[500,1500,0],[0,0,750]])
assert cell["lorentz"]==[dict(pole,delta_epsilon=.75*.4)]
r = yee_current.solve(**dict(case,cells=g["cells"],valid_nm=g["valid_nm"]))
assert r["cell_dissipated_J"][0]>0
for row in r["lines"][1:]:
    print(row["wavelength_nm"],row["pulse_minus_open"])
    assert abs(complex(*row["fine"]["channels"]["y"]["amplitude"]))>1e-4
# A tilted, rank-one crystal must stay admissible even at the passive boundary.
tilt = [[1,0,0],[0,c,-c],[0,c,c]]
single = yee_geometry.tensors(**grid,materials=materials,regions=[dict(a,rotation=tilt)])
cell = single["cells"][0]
v = np.array([c,.5,.5])
z = np.array([0,-c,c])
np.testing.assert_allclose(cell["epsilon_r"],np.eye(3)+4*np.outer(v,v)+np.outer(z,z))
yee_current.solve(**dict(case,cells=single["cells"],method="open"))
with np.testing.assert_raises(ValueError):
    yee_geometry.tensors(**grid,materials=materials,regions=[dict(a,material_rotation=-np.eye(3))])
