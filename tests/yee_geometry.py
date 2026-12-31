"""Synthetic ordered CSG, independent susceptibility and in-grid equivalence."""
import math
import numpy as np
from os_photonics.yee3d import solve, C, EPS
from os_photonics.yee_geometry import build, spectrum

omega = 2*math.pi*C/(600*1e-9)
pole = dict(omega_rad_s=omega, gamma_s_inv=omega/10, delta_epsilon=2.)
materials = dict(a=dict(source="synthetic",valid_nm=[400,700],epsilon_r=2.,sigma_S_m=0.),
                 b=dict(source="synthetic",valid_nm=[500,900],epsilon_r=4.,sigma_S_m=EPS*omega,
                        lorentz=[pole]))
a = dict(kind="box", center_nm=[75,75,75], size_nm=[50]*3, material="a")
b = dict(a, center_nm=[62.5,75,75], size_nm=[50,25,50], material="b",
         rotation=[[0,-1,0],[1,0,0],[0,0,1]])
grid = dict(shape=[4,4,4], pitch_nm=50)
case = build(**grid, materials=materials, regions=[a,b], samples=2)
assert case["volume_nm3"] == dict(a=62500., b=62500.)
assert case["fractions"] == [dict(a=.5,b=.5)]
expected = [dict(ijk=[1]*3,epsilon_r=3.,sigma_S_m=.5*EPS*omega,
                 lorentz=[dict(pole,delta_epsilon=1.)])]
assert case["cells"] == expected
values = spectrum(geometry=case,wavelengths_nm=[450,600,750])["lines"]
assert values[0]["epsilon_r"] is values[2]["epsilon_r"] is None
np.testing.assert_allclose(values[1]["epsilon_r"], [[3.,10.5]], rtol=1e-14)
print(values)
opts = dict(grid, source="synthetic",courant=.5,steps=8,probes=[],save_fields=True,
            drives=[dict(axis="x",ijk=[1,1,1],J_A_m2=[1e12]+[0]*7)])
assert solve(**opts,cells=case["cells"]) == solve(**opts,cells=expected)
# Interior void and finite cylinder have known volumes.
cylinder = dict(kind="cylinder",center_nm=[100]*3,size_nm=[150,100,150],material="a")
void = dict(cylinder, kind="ellipsoid", size_nm=[80,60,100], material=None)
out = build(**grid,materials=materials,regions=[cylinder,void],samples=24)
exact = math.pi*(75*50*150-4/3*40*30*50)
print(out["volume_nm3"]["a"],exact)
assert abs(out["volume_nm3"]["a"]/exact-1) < .01
with np.testing.assert_raises(ValueError):
    build(**grid,materials=materials,regions=[dict(a,rotation=[[1,1,0],[0,1,0],[0,0,1]])])
singular = dict(materials,b=dict(materials["b"],lorentz=[dict(pole,gamma_s_inv=0.)]))
case = build(**grid,materials=singular,regions=[a,b],samples=2)
assert spectrum(geometry=case,wavelengths_nm=[600])["lines"][0]["status"] == "singular"
