"""Two-dipole scalar Weyl-pupil solution at a bare glass interface."""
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
quadrature = [dict(K=[x,0],weight_K2=.5) for x in (0,1.25,1.8)]
def face(side):
    bank = near.weyl_bank(table,side=side,wavelength_nm=600,nodes=quadrature,both=True)
    return dict(cells=args["cells"],pitch_nm=40,points_nm=[[0,0,0]],
                return_bank=json.loads(json.dumps(bank)))

job = dict(front=face("R"),rear=face("T"),beams=[dict(ps_V_m=[[0,0],[0,2]],angle_deg=0)],
           wavelength_nm=600,tolerance_V_m=1e-8,tolerance_A_m=1e-10,tolerance_W=1e-25)
out = near.bilateral(table,**job)
assert out["status"]=="within_tolerance"
# y-polarized sources on a common vertical axis at z=-70 and +110 nm.
# The latter includes a 40 nm glass layer. Transmission/q is reciprocal.
n = np.array([1.,1.5])
inv = (eps+2*n*n)/(3*n*n*(k*40)**3*(eps-n*n))
matrix = np.diag(inv-1j*n/(6*np.pi))
for node in quadrature:
    q,b = np.sqrt(n*n-node["K"][0]**2+0j)
    u,v = np.exp(1j*k*np.array([70*q,110*b]))
    matrix -= 1j*.5/(8*np.pi**2*(q+b))*np.array([
        [(q-b)/q*u*u,2*u*v],[2*u*v,(b-q)/b*v*v]])
base = [np.exp(-1j*k*70)-.2*np.exp(1j*k*70),.8*np.exp(1j*k*1.5*110)]
moment = np.linalg.solve(matrix,2j*np.array(base))
expected = -inv.imag*abs(moment)**2/(2*376.730313*(k*1e9)**2)
actual = [out["faces"][side]["cell_absorbed_W"][0] for side in "RT"]
print(expected,actual,out["balance_error_W"])
np.testing.assert_allclose(actual,expected,rtol=1e-11,atol=0)
assert abs(out["balance_error_W"])<1e-12*sum(expected)
assert { (r["source_side"],r["target_side"]) for r in out["return_checks"] }==set(product("RT",repeat=2))
del job["rear"]["return_bank"]["nodes"][0]["transmitted"]
try:
    near.bilateral(table,**job)
except ValueError as exc:
    assert "both=True" in str(exc)
else:
    raise AssertionError("missing transmission data")

# Replace the removed bank record and calibrate a split detector.
job["rear"] = face("T")
channel = dict(dark_A=1e-20,limit_A=1e-18)
sensor = dict(source="synthetic split",kind="synthetic",wavelength_nm=600,
              positive=channel,negative=channel,
              R=[dict(center_nm=[0,0,70],A_per_absorbed_W=.5,collection=[.8,.1])],
              T=[dict(center_nm=[0,0,70],A_per_absorbed_W=.4,collection=[0,1])])
reading = near.detect(table,**job,calibration=sensor,tolerance_A=1e-25)
assert reading["status"]=="within_tolerance"
difference = .35*expected[0]-.4*expected[1]
np.testing.assert_allclose(reading["readings"]["difference_A"],difference,rtol=1e-10,atol=0)
print(reading["readings"])
# Add a second cell to the rear array. A blocked contact changes only collection.
job["rear"]["cells"] = args["cells"]+[dict(n=[1.8,.1],center_nm=[92,0,70])]
sensor["T"].append(dict(center_nm=[92,0,70],A_per_absorbed_W=.4,collection=[0,0]))
dark = near.detect(table,**job,calibration=sensor,tolerance_A=1e-25)
sensor["T"][1]["collection"] = [1,0]
sensor["positive"] = dict(channel,limit_A=1e-20)
active = near.detect(table,**job,calibration=sensor,tolerance_A=1e-25)
assert active["status"]=="overload" and active["overload"]==[True,False]
np.testing.assert_allclose(active["readings"]["positive_A"]-dark["readings"]["positive_A"],
                           .4*dark["optical"]["faces"]["T"]["cell_absorbed_W"][1],atol=0)
