"""Compare against independent clipping, steady geometry and heat evolution."""
import json
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.integrate import solve_ivp
from os_photonics import patch_motion as motion, patch_body

# A tilted tetrahedron spanning several bins. The volume to the right of
# x=a is a smaller similar tetrahedron, regardless of transverse shear.
tet = np.array([[0,0,0],[3.1,.7,-.6],[0,2.1,1.7],[0,-.9,2.4]])
pieces = list(motion._pieces(tet,1.))
for j in range(4):
    close(sum(v for (i,_,_),v in pieces if i>=j),
          3.1*(2.1*2.4+.9*1.7)/6*(1-j/3.1)**3,rtol=1e-11)

job = motion.example()
raw = json.dumps(job)
with tempfile.TemporaryDirectory() as d:
    path = Path(d)/"run.zip"
    result = motion.write(path,**job)
    assert raw==json.dumps(job) and result["status"]=="computed"
    try:
        motion.write(path,**job)
        raise AssertionError("overwrote an existing field file")
    except FileExistsError:
        pass
    rows = result["history"]
    cold = motion.read(path,0)
    hot = motion.read(path,1)
    swap = motion.read(path,1,[2],line=0)
    assert swap["status"]=="frozen_only" and len(swap["results"])==1
    q = swap["frozen_ledger"]
    close(q["mapped_W"]+q["omitted_W"],2*sum(hot["results"][0]["fine"]["part_W"]))
    assert hot["step"]["ledger"]["lines"][0]["source_W"]==0
    assert hot["lines"]!=cold["lines"]
    assert hot["results"][0]["fine"]["edge_E_V_m"]!=cold["results"][0]["fine"]["edge_E_V_m"]

    # Read a frozen hot line and integrate total transverse power on the
    # discrete dispersion sphere separately from the solver hemispheres.
    mu,w = np.polynomial.legendre.leggauss(20)
    phi = np.arange(41)*2*np.pi/41
    r = np.sqrt(1-mu[:,None]**2)*np.exp(1j*phi)
    n = np.stack((r.real,r.imag,np.broadcast_to(mu[:,None],r.shape)),axis=-1).reshape(-1,3)
    angular = motion.angles(path,1,0,n,power_scale=2)
    flux = 2*np.pi*(w@np.array(angular["power_W_sr"]).reshape(r.shape).mean(axis=1))
    close(flux,q["lines"][0]["source_W"]-q["mapped_W"]-q["omitted_W"],rtol=1e-9)
    print("reweighted hot line, outgoing W",flux)

# Cold analytic boxes give the same fields up to edge permutation.
case = job["case"]
boxes = [{key:[a[j+i] for a,j in zip(case["axes_nm"],s["ijk"])]
          for i,key in enumerate(("low_nm","high_nm"))} for s in case["sites"]]
flat = patch_body.scatter(source=case["source"],pitch_nm=case["pitch_nm"],
                          lines=cold["lines"],boxes=boxes)
for a,b in zip(flat["results"],cold["results"]):
    close(a["fine"]["source_W"],b["fine"]["source_W"],rtol=1e-11)
    close(sum(a["fine"]["part_W"]),sum(b["fine"]["part_W"]),rtol=1e-11)

# The hot volume changes under all three Cartesian displacements.
x = np.array(rows[1]["mechanics"]["nodes_nm"])
u = x-np.array(rows[0]["mechanics"]["nodes_nm"])
assert min(abs(u).max(axis=0))>1e-7
print("peak xyz nm",abs(u).max(axis=0))
xyz = x[np.array(rows[1]["mechanics"]["request"]["tetrahedra"])]
close(np.bincount([p["tetrahedron"] for p in hot["parts"]],
                  weights=[p["volume_nm3"] for p in hot["parts"]]),
      abs(np.einsum("ij,ij->i",xyz[:,1]-xyz[:,0],
                    np.cross(xyz[:,2]-xyz[:,0],xyz[:,3]-xyz[:,0])))/6,rtol=1e-10)
assert rows[0]["thermal_request"]["links"]!=rows[1]["thermal_request"]["links"]
# First vertical link across materials, site 0 to 4, matched area.
links = {(a,b):g for a,b,g in rows[0]["thermal_request"]["links"]}
close(links[0,4],40*34*1e-9/(12/.6+12.5/1.2))
for row in rows:
    r = row["thermal_request"]
    l = row["ledger"]
    def rhs(t,y):
        p = np.array(r["power_W"])
        for a,b,g in r["links"]:
            flow = g*(y[b]-y[a])
            p[a] += flow
            p[b] -= flow
        for a,g,T in r["convection"]:
            p[a] += g*(T-y[a])
        return p/r["capacity_J_K"]
    numeric = solve_ivp(rhs,r["times_s"],r["initial_K"],rtol=1e-12,atol=1e-12)
    assert numeric.success
    close(numeric.y[:,-1],row["end_K"],atol=1e-8,rtol=0)
    close(l["stored_J"]+l["environment_J"],row["duration_s"]*l["mapped_W"],atol=1e-26)
    for line in l["lines"]:
        close(line["negative_z_W"]+line["positive_z_W"]+line["mapped_W"]+line["omitted_W"],
              line["source_W"],rtol=1e-9)
    close(sum(l["depth_omitted_W"]),l["omitted_W"])
    close(sum(l["material_mapped_W"]),l["mapped_W"])
    print("peak K, mapped W, omitted W, residual J",
          max(row["end_K"]),l["mapped_W"],l["omitted_W"],l["imbalance_J"])
assert rows[-1]["ledger"]["stored_J"]<0 and rows[-1]["ledger"]["input_J"]==0
assert motion.solve(**job,max_omitted_W=0)["status"]=="outside_window_budget"
bad = motion.solve(**dict(job,case=dict(case,nodes=12)))
assert bad["status"]=="unresolved_optical" and "end_K" not in bad["history"][0]
print("12 to 24",bad["history"][0]["max_change"])
