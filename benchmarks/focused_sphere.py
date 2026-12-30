"""Finite absorption at a vector focus, even for a dark on-axis field."""
import json
from os_photonics import solve


example = solve(dict(task="examples"))["miefocus"]
for basis in ("radial", "azimuthal"):
    ref = solve(dict(example, basis=basis))["result"]
    assert abs(ref["balance_error_W"]) < 1e-15
    assert ref["absorbed_W"] > 4e-8
    errors = []
    for d in (3, 5):
        sphere = dict(n=example["n"], radius_nm=example["radius_nm"], diameter_cells=d)
        device = dict(wavelength_nm=example["wavelength_nm"], sphere=sphere)
        model = dict(task="voxfocus", device=device, power_W=example["power_W"],
                     source="synthetic", na=example["na"], basis=basis)
        out = solve(model)["result"]
        assert out["status"] == "converged"
        assert abs(out["balance_error_W"]) < 1e-12
        errors.append(out["absorbed_W"]/ref["absorbed_W"]-1)
        delta = {key: out[key]-ref[key] for key in
                 ("absorbed_W", "reflected_W", "scattered_W", "collected_W")}
        print(json.dumps(dict(focused_sphere=basis, diameter_cells=d,
                              reference_W=ref["absorbed_W"], delta=delta)))
    assert abs(errors[1]) < abs(errors[0])
    if basis == "radial":
        assert abs(errors[1]) < .01
    else:
        assert -.07 < errors[1] < -.05

    request = dict(example,basis=basis,axial_scan_nm=[-700.,0.,700.])
    other = dict(request,nodes=48,max_order=ref["max_order"]+4)
    scan,hold = [r["result"]["axial"] for r in solve([request,other])]
    assert scan[0]["force_N"]>0>scan[-1]["force_N"]
    assert abs(scan[0]["absorbed_W"]-scan[-1]["absorbed_W"])<1e-19
    for row,test in zip(scan,hold):
        assert abs(row["force_N"]-test["force_N"])<1e-26
        assert abs(row["force_N"]-row["angular_force_N"])<1e-26
        print("Axial",basis,row["z_nm"],row["absorbed_W"],row["force_N"])

    # Keep the sphere at coordinate zero and translate the focus instead.
    for row in (scan[0],scan[-1]):
        errors = []
        for diameter in (3,5):
            q = dict(model,device=dict(device,sphere=dict(sphere,diameter_cells=diameter)),
                     focus_nm=[0,0,-row["z_nm"]],momentum=True,radial=20)
            result = solve(q)["result"]
            assert result["status"]=="converged"
            m = result["momentum"]
            assert m["recoil_grid_change_N"]<1e-26
            error = m["force_N"][2]/row["force_N"]-1
            errors.append(abs(error))
            print("Voxel force",basis,diameter,row["z_nm"],m["force_N"][2],error)
        assert errors[1]<errors[0] and errors[1]<(.006 if basis=="radial" else .04)
