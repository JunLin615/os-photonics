"""A short, machine-readable set of synthetic physical references."""
import json
import math

from os_photonics import solve

examples = solve({"task": "examples"})
cases = {
    "Fresnel": dict(task="film", wavelength_nm=600, substrate_n=1.5, polarization="s"),
    "incoherent": examples["backside"],
    "propagation": examples["waves"],
    "delay": examples["delay"],
    "Bragg": examples["bragg"],
    "rotated_plate": examples["anisotropic"],
    "interference": examples["wavefront"],
    "coupling": examples["coupling"],
}
out = dict(zip(cases, (row["result"] for row in solve(list(cases.values())))))
checks = []


def compare(case, quantity, unit, value, reference, atol):
    error = abs(value-reference)
    checks.append(dict(case=case, quantity=quantity, unit=unit, computed=value,
                       reference=reference, absolute_error=error, atol=atol, passed=error <= atol))


compare("Fresnel", "r.real", "1", out["Fresnel"]["r"][0], -1/5, 1e-12)
compare("Fresnel", "T", "1", out["Fresnel"]["T"], 24/25, 1e-12)
compare("incoherent", "R", "1", out["incoherent"]["R"], 1/13, 1e-12)
compare("propagation", "field.imag", "1", out["propagation"]["field"][0][0][1], 1, 1e-12)
compare("delay", "transmitted group delay", "fs", out["delay"]["t"]["gd_fs"],
        300/299.792458, 1e-9)
compare("Bragg", "R", "1", out["Bragg"]["R"], math.tanh(1)**2, 1e-12)
compare("rotated_plate", "t_xy.real", "1", out["rotated_plate"]["t"][0][1][0], 1, 1e-12)
compare("interference", "axial intensity ratio", "1",
        out["interference"]["plane_removed"]["relative_axial_intensity"], 0, 1e-12)

# Cauchy-Schwarz saturation when the input is the normalized guided mode.
coupling = cases["coupling"]
guide = solve(dict(examples["channel"], index_grid=coupling["index_grid"]))["result"]
field = [[[x, 0] for x in row] for row in guide["modes"][0]["field_m_inv"]]
reinjected = solve(dict(coupling, field=field))["result"]
compare("coupling", "mode reinjection", "1", reinjected["cases"][0]["coupled_fraction"],
        1, 1e-9)

print(json.dumps(dict(source="synthetic", checks=checks), allow_nan=False))
if not all(c["passed"] for c in checks):
    raise SystemExit(1)
