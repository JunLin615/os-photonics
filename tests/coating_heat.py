"""Two mapped sites with matched plate attenuation and no reflections."""
from math import exp, isclose, log, pi
from os_photonics import solve

job = solve(dict(task="examples"))["coating_batch"]
job["heat_frame"] = dict(source="synthetic", origin_m=[1,2,3],
                         axes_bench=[[0,1,0],[-1,0,0],[0,0,1]])
stack = dict(substrate_n=1, substrate_thickness_nm=1e6, coherence=0,
             alpha_power_m_inv=1000*log(2), layers=[],back_layers=[])
job["candidates"] = [dict(id="matched",stack=stack)]
c = job["calibration"]
del c["process"]
c["specimens"] = [dict(id="reference",source="synthetic",use_product=True,site="A")]
c["observations"] = [dict(c["observations"][0],specimen="reference",value=0)]
c["site_map"] = dict(source="synthetic",material_ids=[],points=[
    dict(id=s,x_mm=x,y_mm=0,delta_nm=[]) for s,x in [("A",0),("B",1)]])
# The calibration observes the reference. Each sampled site gets its own rays.
rays = [dict(site=s,power_W=p,wavelength_nm=600,angle_deg=0,polarization="unpolarized")
        for s,p in [("A",.25),("B",1.5),("A",.25)]]
band = dict(id="lamp",quantity="T",min=.4,rays=rays)
job["bands"] = [band]
def evaluate():
    return solve(job)["result"]["products"][0]["bands"][0]
r = evaluate()
heat = r["heat"]
assert heat["points_m"] == [[1,2,3],[1,2.001,3]]
assert all(isclose(a,b) for a,b in zip(heat["power_W"],[.25,.75]))
assert isclose(heat["total_W"],1) and abs(r["balance_error_W"])<1e-14
assert isclose(r["columns"][1]["substrate_W"],.75)
band["uncovered_W"] = .1
partial = evaluate()
assert partial["heat"] is None and partial["known_heat"] == heat

# Reproduce the original point contract in the identity frame.
job["heat_frame"].update(origin_m=[0,0,0], axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
del band["uncovered_W"]
assert evaluate()["heat"]["points_m"] == [[0,0,0],[.001,0,0]]
layer = dict(n=[1,.1],material_id="loss",thickness_nm=75)
stack.update(layers=[layer],back_layers=[layer])
c["site_map"]["material_ids"] = ["loss","loss"]
for point in c["site_map"]["points"]:
    point["delta_nm"] = [0,0]
r = evaluate()
assert all(col["front_W"][0]>0 and col["back_W"][0]>0 for col in r["columns"])
assert abs(r["balance_error_W"]) < 1e-12
job["candidates"][0]["stack"] = dict(layers=[layer],substrate_n=[1,.1])
c["site_map"]["material_ids"].pop()
for point in c["site_map"]["points"]:
    point["delta_nm"].pop()
r = evaluate()
assert all(col["substrate_W"] is None for col in r["columns"])
assert isclose(r["heat"]["total_W"],2*(1-.01/4.01)*(1-exp(-4*pi*.1*75/600)))
