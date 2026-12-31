"""Independent scalar Weyl-pupil solution at a bare glass interface."""
import json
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
k = 2*np.pi/600
eps = (1.7+.15j)**2
for side,n,m,t,d in [("R",1,1.5,-.2,0),("T",1.5,1,.8,40)]:
    # y polarization with x-directed spatial frequencies isolates the TE block.
    job = dict(args,side=side,beams=[dict(ps_V_m=[[0,0],[0,2]],angle_deg=0)])
    quadrature = [dict(K=[x,0],weight_K2=.5) for x in (0,1.25,1.8)]
    bank = near.weyl_bank(table,side=side,wavelength_nm=600,nodes=quadrature)
    out = near.scatter(table,return_bank=json.loads(json.dumps(bank)),**job)
    assert out["status"]=="within_tolerance"
    g = 0j
    for item in quadrature:
        x = item["K"][0]
        q,b = (np.sqrt(index**2-x*x+0j) for index in (n,m))
        g += 1j*.5/(8*np.pi**2*q)*(q-b)/(q+b)*np.exp(2j*k*q*(70+d))
    inv = (eps+2*n*n)/(3*n*n*(k*40)**3*(eps-n*n))
    moment = 2*t*np.exp(1j*k*n*(70+d))/(inv-1j*n/(6*np.pi)-g)
    expected = -inv.imag*abs(moment)**2/(2*376.730313*(k*1e9)**2)
    print(side,expected,out["cell_absorbed_W"],out["return_work_W"])
    assert abs(out["cell_absorbed_W"][0]/expected-1)<1e-11
    assert abs(out["balance_error_W"])<1e-12*expected
    try:
        near.scatter(table,return_bank=bank,**dict(job,side="R" if side=="T" else "T"))
    except ValueError:
        pass
    else:
        raise AssertionError("face mismatch")
