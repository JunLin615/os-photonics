"""Weak absorber: absorption per illuminated volume tends to 4πκ I / λ."""
import math
import json
from os_photonics import order_process

kappa = 1e-5
model = dict(solver="crossed",source="synthetic dilute",harmonics=[1,2],tolerance=.01,
             nodes=[dict(wavelength_nm=600,angle_deg=15,azimuth_deg=20,
                         materials=dict(g=[1,kappa],air=1))])
design = dict(period_nm=120,period_y_nm=40,layers=[
    dict(thickness_nm=40,indices=[["air","g"]],widths_x_nm=[80,40])])
line = dict(wavelength_nm=600,angle_deg=15,azimuth_deg=20,power_W=1e-11,jones=[[0,0],[1,0]])
receiver = dict(lines=[line],axis=[0,0,1],half_angle_deg=45)
report = order_process.solve(model=model,designs=dict(pixels=design),
                             scenarios=dict(nominal=[{}],expanded=[dict(dx_nm=40,edges_x_nm=[-40])]),
                             min_width_nm=20,min_depth_nm=20,
                             requirements=[dict(receiver=receiver,lower_W=.99e-11,upper_W=1e-11)])
assert report["shortlist"]==["pixels"]
job = dict(periods=[2,1],pixel_nm=40,lines=[line],tolerance_W=1e-19,missing=[[1,0]])
out = order_process.patch(report,**job)
json.dumps(out,allow_nan=False)
for i,label in enumerate(("nominal","expanded"),1):
    row = out["designs"]["pixels"][label]
    result = row["lines"][0]
    small,large = result["levels"]
    print(label,row["status"],result.get("finite_minus_periodic_W"),result.get("tile_layer_change_W"))
    print(result["periodic_W"],large["finite"]["absorption_W"],small["incident"])
    assert row["status"]=="unresolved" and "finite_W" not in row
    assert small["cubes"]==i and large["cubes"]==8*i
    assert small["finite"]["sites"][0]["center_nm"]==[-20,0,20]
    assert math.isclose(large["footprint_W"],line["power_W"])
    # Fraction of projected beam covering material is i/6 after one tile removal.
    predicted = line["power_W"]*i/6*4*math.pi*kappa*40/600/math.cos(math.radians(15))
    theta,phi = map(math.radians,(15,20))
    direction = (math.sin(theta)*math.cos(phi),math.sin(theta)*math.sin(phi),math.cos(theta))
    for level,pitch in zip((small,large),(40,20)):
        args = [math.pi*pitch*x/600 for x in direction]
        average = math.prod(math.sin(a)/a for a in args)
        assert math.isclose(level["finite"]["absorption_W"],predicted*average**2,rel_tol=.0001)
    assert math.isclose(result["periodic_W"][1],2*predicted,rel_tol=.0001)
dimmer = order_process.patch(report,**dict(job,lines=[dict(line,power_W=1e-12)]))
for label,row in dimmer["designs"]["pixels"].items():
    assert row["status"]=="within_tolerance"
    prior = out["designs"]["pixels"][label]["lines"][0]["levels"][1]
    assert math.isclose(row["finite_W"]*10,prior["finite"]["absorption_W"])
assert order_process.patch(report,**job,max_solves=3)["reason"]=="solve_budget"
try:
    order_process.patch(report,**dict(job,pixel_nm=30))
except ValueError as e:
    assert "register" in str(e)
else:
    raise AssertionError("misaligned edges")
