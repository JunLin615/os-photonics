"""Independent scalar Weyl-pupil solution at a bare glass interface."""
import numpy as np
from itertools import product
from os_photonics import order_near as near, order_bank

geometry = dict(period_nm=220,layers=[dict(thickness_nm=40,indices=[["glass"]])])
nodes = [dict(wavelength_nm=w,angle_deg=a,azimuth_deg=0,substrate_n=1.5,materials={"glass":1.5})
         for w,a in [*product([600,610],[0,10]),(605,5)]]
raw = order_bank.solve(source="synthetic interface",solver="crossed",geometry=geometry,
                       nodes=nodes,harmonics=[1,2],tolerance=1e-7,exterior_fields=True)
table = near.reduce_grid(raw,tolerance_xy=.1,knots_nm=[600,610],angles_deg=[0,10],
                         max_step_nm=10,max_step_deg=10,tolerance=.1)
args = dict(side="R",wavelength_nm=600,beams=[dict(ps_V_m=[[2,0],[0,0]],angle_deg=0)],
            cells=[dict(n=[1.7,.15],center_nm=[0,0,70])],pitch_nm=40,points_nm=[[0,0,0]],
            tolerance_V_m=1e-8,tolerance_A_m=1e-10,tolerance_W=1e-25)
pupil = [dict(angle_deg=0,azimuth_deg=0,weight_sr=.5)]
base = near.scatter(table,**args)
out = near.scatter(table,return_pupil=pupil,**args)
assert out["status"]=="within_tolerance"
k = 2*np.pi/600
eps = (1.7+.15j)**2
inv = (eps+2)/(3*(k*40)**3*(eps-1))
r = -.2
phase = np.exp(1j*k*70)
g = 1j*.5*r*phase**2/(8*np.pi**2)
moment = 2*r*phase/(inv-1j/(6*np.pi)-g)
expected = -inv.imag*abs(moment)**2/(2*376.730313*(k*1e9)**2)
print(base["cell_absorbed_W"],out["cell_absorbed_W"],expected,out["return_work_W"])
assert abs(out["cell_absorbed_W"][0]/expected-1)<1e-11
assert abs(base["cell_absorbed_W"][0]/expected-1)>1e-5
assert abs(out["balance_error_W"])<1e-12*expected
assert near.scatter(table,return_pupil=[dict(pupil[0],angle_deg=20)],**args)["status"]=="unresolved"
full = near.scatter(table,return_pupil=pupil,include_incident=True,**args)
ratio = abs((1/phase+r*phase)/(r*phase))**2
assert abs(full["cell_absorbed_W"][0]/expected/ratio-1)<1e-11
