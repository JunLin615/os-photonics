"""Independent oblique solver, lossless reference and local Poynting theorem."""
import numpy as np
from os_photonics import solve
from os_photonics.focus_loss import solve as focus
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
r = focus(**case)
assert r["status"]=="computed"
print(r["absorbed_W"],r["balance_error_W"])
assert r["absorbed_W"][0]>.0003 and abs(r["absorbed_W"][1])<1e-14

# Integrate the independent Berreman solution in ordinary cosine coordinates
# on a subcritical and a supercritical annulus.
for inner,outer in ((.2,.85),(1.1,1.4)):
    pupil = dict(case["glass_pupil"],inner_na=inner,na=outer)
    result = focus(**dict(case,glass_pupil=pupil))
    l,h = np.sqrt(1-(np.array([outer,inner])/1.5)**2)
    nodes,weights = np.polynomial.legendre.leggauss(28)
    layers = [dict(axis=[0,0,1],n_o=row["n"],n_e=row.get("n_z",row["n"]),
                   thickness_nm=row["thickness_nm"]) for row in reversed(case["support_layers"])]
    refs = solve([dict(task="oblique",incident_n=1.5,substrate_n=1,wavelength_nm=532,layers=layers,
                       angle_deg=float(np.degrees(np.arccos((l+h+(h-l)*u)/2)))) for u in nodes])
    expected = np.zeros(4)
    for data,weight in zip(refs,weights):
        ref = data["result"]
        expected += weight*np.sum([ref["R"],ref["T"],*ref["layer_A"][::-1]],axis=1)/4
    actual = np.array([result["reflected_W"],result["transmitted_W"],*result["absorbed_W"]])/.001
    print(inner,actual,abs(actual-expected).max())
    assert abs(actual-expected).max()<1e-10

# Divergence of the coherent flux must match local anisotropic heat.
point = case["near_nm"][0]
d = .01
points = [[v+sign*d*(i==j) for j,v in enumerate(point)] for i in range(3) for sign in (1,-1)]
rows = focus(**dict(case,near_nm=points))["rows"]
heat = sum((rows[2*i+1]["poynting_W_m2"][i]-rows[2*i]["poynting_W_m2"][i])/(2*d*1e-9)
           for i in range(3))
assert abs(heat/r["rows"][0]["density_W_m3"]-1)<1e-7

# Compare empty fields in the separate immersed patch solver.
layers = [dict(n=1.24,n_z=1.29,thickness_nm=110),dict(n=1.42,thickness_nm=30)]
pupil = dict(case["glass_pupil"],source="synthetic")
support = dict(n=1.5,glass_pupil=pupil,support_layers=layers,gap_nm=15,panels=5,
               polarization=case["jones"],near_nm=case["near_nm"],feedback_rtol=1e-11)
patch = solve(dict(task="array_patch",operation="finite",source="synthetic",periods=[1,1],
                   indices=[[[1.4,.04]]],pixel_nm=30,support=support,wavelength_nm=532))
row = patch["result"]["finite"]["near"]["rows"][0]
field = focus(**dict(case,support_layers=layers))["rows"][0]
for a,b in (("empty","E"),("empty_h","Z0H")):
    assert np.max(abs(np.array(row[a])-field[b]))<1e-11

opaque = focus(**dict(case,support_layers=[dict(n=[1.8,2],thickness_nm=1e6)]))
assert opaque["transmitted_W"]==0 and opaque["absorbed_W"][0]>0
assert focus(**dict(case,near_nm=[[1200,350,-55]],glass_pupil=dict(pupil,azimuth=6)))["status"]=="quadrature_unresolved"

# Both exterior ports can be immersed. Check against a matched plane,
# then a mismatched single boundary illuminated from the denser medium.
for front in (1.5,1.27):
    pupil = dict(case["glass_pupil"],na=1,inner_na=0)
    out = focus(**dict(case,host_n=front,support_layers=[dict(n=front,thickness_nm=40)],
                       near_nm=[],glass_pupil=pupil))
    u,weights = np.polynomial.legendre.leggauss(32)
    v = 1.5*(1-(1-u)*(1-np.sqrt(1-1/1.5**2))/2)
    w = np.sqrt(front**2-1.5**2+v**2)
    expected = weights@(((v-w)/(v+w))**2+
                        ((v*front**2-w*1.5**2)/(v*front**2+w*1.5**2))**2)/4
    assert abs(out["reflected_W"]/out["incident_W"]-expected)<1e-12
    assert abs(out["transmitted_W"]/out["incident_W"]+expected-1)<1e-12
