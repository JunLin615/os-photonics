"""Synthetic finite volume, independent angular sum and solid/heat checks."""
import json

import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import patch_body, yee3d

job = patch_body.example()
raw = json.dumps(job)
s = patch_body.solve(**job)
assert s["status"]=="converged" and len(s["history"])>=2 and raw==json.dumps(job)
json.dumps(s,allow_nan=False)
l,m,o = s["ledger"],s["mechanics"],s["optical"]
print("mapped, omitted, mismatch W",l["mapped_W"],l["omitted_W"],l["balance_W"])
T = np.array(s["thermal"]["temperature_K"]).reshape(5,4,4)
close((T[-1]-300).sum()*1.2*2*25e-9,l["mapped_W"],rtol=2e-8)
close(sum(l["material_omitted_W"]),l["omitted_W"])
close(sum(l["depth_mapped_W"]),l["mapped_W"])
close(np.sum(m["result"]["reaction_N"],axis=0),0,atol=1e-20)
# Recompute volumetric strain, hydrostatic stress and the hot complex index.
tet = np.array(m["request"]["tetrahedra"])
x,u = [np.array(a)[tet] for a in (m["request"]["nodes_m"],m["result"]["displacement_m"])]
grad = np.linalg.solve(x[:,1:]-x[:,:1],u[:,1:]-u[:,:1])
dilation = np.trace(grad,axis1=1,axis2=2).reshape(-1,6).mean(axis=1)
for i,site in enumerate(job["case"]["sites"]):
    k = site["material"]
    law = job["laws"][k]
    d = s["used_K"][i]-law["reference_K"]
    pressure = (dilation[i]/3-law["alpha_per_K"]*d)*law["E_Pa"]/(1-2*law["nu"])
    close(pressure,m["mean_stress_Pa"][i],atol=1e-9)
    for hot,cold in zip(o["lines"],job["case"]["lines"]):
        shift = complex(*hot["indices"][i])-complex(*cold["indices"][k])
        close(shift,pressure*law["dn_per_Pa"]+d*complex(law["dn_per_K"],law["dk_per_K"]),
              atol=1e-15)
    if k==1:
        b = o["boxes"][i]["high_nm"][2]
        assert b!=25 and b==o["boxes"][i+6]["low_nm"][2]
print("buried z nm",m["face_z_nm"][4:10])
# Direct vacuum far-field integration over unit p/t directions, independently
# rebuilding each edge moment from the fractional box volumes.
h = o["pitch_nm"]
mu,w = np.polynomial.legendre.leggauss(28)
phi = np.arange(59)*2*np.pi/59
r = np.sqrt(1-mu[:,None]**2)*np.exp(1j*phi)
unit = np.stack((r.real,r.imag,np.broadcast_to(mu[:,None],r.shape)),axis=-1).reshape(-1,3)
for line,row in zip(o["lines"],o["results"]):
    t = 2*np.pi*h/line["wavelength_nm"]
    q = 2*np.arcsin(unit*t/2)
    fine = row["fine"]
    moments = {}
    for d in line["drives"]:
        axis = "xyz".index(d["axis"])
        point = 2*np.array(d["ijk"])-1
        point[axis] += 1
        moments[tuple(point),axis] = complex(*d["P_over_eps0_V_m"])
    for (point,axis),field in zip(o["edges"],fine["edge_E_V_m"]):
        chi = 0j
        for part in o["parts"]:
            offset = np.abs(np.array(point)-2*np.array(o["cells"][part["cell"]]))
            if offset[axis]==0 and sum(offset)==2 and max(offset)==1:
                n = complex(*line["indices"][part["box"]])
                chi += (n*n-1)*part["volume_nm3"]/h**3/4
        moments[tuple(point),axis] = chi*complex(*field)
    total = np.zeros(unit.shape,complex)
    for (point,axis),amp in moments.items():
        total[:,axis] += amp*np.exp(-.5j*(q@point))
    power = np.linalg.norm(np.cross(total,unit),axis=1)**2/np.cos(q/2).prod(axis=1)
    far = (h*1e-9*t**2/(4*np.pi))**2*2*np.pi*(w@power.reshape(r.shape).mean(axis=1))
    close(far/(2*yee3d.MU*yee3d.C),fine["source_W"]-sum(fine["part_W"]),rtol=1e-9)
    close(far/(2*yee3d.MU*yee3d.C),sum(fine["states"]["total"].values()),rtol=1e-10)
assert patch_body.solve(**job,max_omitted_W=1e-11)["status"]=="outside_window_budget"
bad = patch_body.solve(**dict(job,case=dict(job["case"],nodes=12)))
print("12 to 24",[r["max_change"] for r in bad["optical"]["results"]])
assert bad["status"]=="unresolved_optical" and "thermal" not in bad
