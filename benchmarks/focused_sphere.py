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
