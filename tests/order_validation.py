"""Disjoint coherent readout check with whole-period flux and a partial pixel."""
from os_photonics import order_bank, order_spectrum, order_pixels
from os_photonics.utilities import guide
import json
import math

job = guide("order_bank")["example"]
def bank(points):
    nodes = [dict(job["nodes"][0],wavelength_nm=w,angle_deg=a) for w,a in points]
    return order_bank.solve(**dict(job,nodes=nodes))

training = bank([(w,a) for w in (600,610) for a in (18,20)]+[(605,19)])
table = order_spectrum.reduce_grid(training,knots_nm=[600,610],angles_deg=[18,20],
                                    max_step_nm=10,max_step_deg=2,tolerance=.002)
fresh = json.loads(json.dumps(bank([(607,19.3),(607,18.4)])))
beams = [dict(angle_deg=a,azimuth_deg=31,ps_sqrt_W_m2=[[600,0],[0,800]]) for a in (19.3,18.4)]
window = dict(center_nm=[51,34,800],size_nm=[500,435],u=[1,0,0],v=[0,1,0])
job_args = dict(wavelength_nm=607,beams=beams[:1],side="T",pixels=[window],reference=fresh,
                tolerance_W=1e-8)
def audit(**kw):
    return order_pixels.validate(table,**dict(job_args,**kw))

row = audit()["pixels"][0]
for field,key in [("coarse","coarse"),("fine","orders")]:
    total = 0.
    for order in fresh["nodes"][0][key]:
        if order["side"]=="T":
            for x,y in order["jones"]:
                total += abs(600*complex(*x)+800j*complex(*y))**2
    assert math.isclose(row[field]["signed_W"],total*500*435*1e-18,rel_tol=1e-12)
job_args.update(beams=beams,pixels=[dict(window,size_nm=[91,125])])
result = audit()
print(result["pixels"])
assert result["status"]=="within_tolerance"
r = result["pixels"][0]
assert r["fine"]["interference_W"]!=0
assert abs(r["interpolation_delta_W"])*abs(r["harmonic_delta_W"])>0
assert audit(tolerance_W=.99*r["sum_abs_changes_W"])["status"]=="unresolved"
assert audit(reference=dict(fresh,nodes=fresh["nodes"][:1]))["pixels"] is None
for w,a in [(605,19),(600,20)]:
    try:
        audit(wavelength_nm=w,beams=[dict(beams[0],angle_deg=a)])
    except ValueError as e:
        assert "exclude" in str(e)
    else:
        raise AssertionError("reused a training or qualification node")
