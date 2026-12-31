"""Independent midpoint linear system and heterogeneous dispersive energy."""
from itertools import product
import numpy as np
from os_photonics.utilities import guide
from os_photonics.yee3d import solve, EPS, C

case = guide("yee3d")["example"]
w,g,r = 2.5e15,4e13,1.5
pole = dict(omega_rad_s=int(w),gamma_s_inv=g,delta_epsilon=r)
edge = dict(axis="z",ijk=[1,1,0])
# Four equal voxels share the excited edge. Solve directly for E,P,V.
material = dict(epsilon_r=1.7,sigma_S_m=500,lorentz=[pole])
case.update(shape=[2,2,2],steps=1,probes=[edge],drives=[dict(edge,J_A_m2=[1e6])],
            cells=[dict(material,ijk=[i,j,0]) for i,j in product(range(2),repeat=2)])
out = solve(**case)
dt = case["courant"]*case["pitch_nm"]*1e-9/C
# Unknowns are final E, P/eps0 and V dt/eps0.
matrix = [[1.7+250*dt/EPS,0,.5],[0,1,-.5],[-r*(dt*w)**2/2,(dt*w)**2/2,1+g*dt/2]]
e,p,v = np.linalg.solve(matrix,[-dt*1e6/EPS,0,0])
np.testing.assert_allclose(out["probes"][0]["E_V_m"],[e],rtol=1e-14,atol=0)
stored = EPS*((v/dt)**2+(w*p)**2)/(2*r*w**2)*(case["pitch_nm"]*1e-9)**3
np.testing.assert_allclose(out["oscillator_J"],stored,rtol=1e-13,atol=0)
assert all(c["damping_J"]>0 for c in out["cells"])
job = guide("yee3d")["example"]
job["cells"][0].update(lorentz=[pole,dict(pole,omega_rad_s=3e15)])
job["cells"].append(dict(ijk=[5,5,4],epsilon_r=1,sigma_S_m=0,lorentz=[dict(pole,gamma_s_inv=0)]))
for pad in (None,14):
    run = solve(**dict(job,vacuum_padding=pad,steps=14,
                drives=[dict(job["drives"][0],J_A_m2=job["drives"][0]["J_A_m2"][:14])]))
    a,b = run["cells"]
    print(a,b,run["balance_J"])
    assert a["ohmic_J"]>0 and a["damping_J"]>0
    assert b["dissipated_J"]==0 and b["oscillator_J"]>0
    assert abs(run["balance_J"])<1e-13*run["work_J"]
    if pad:
        assert abs(run["region_stored_J"]+run["outside_stored_J"]+
                   run["dissipated_J"]-run["work_J"])<1e-13*run["work_J"]
