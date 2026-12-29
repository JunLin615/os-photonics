"""TE cylinder in vacuum. Separate geometry, operator and boundary effects."""
import json
from math import pi, sqrt
from os_photonics import solve

case = solve(dict(task="examples"))["cylinder"]
exact = solve(case)["result"]


def grid(n):
    axis = [2*i+1-n for i in range(n)]
    indices = [[case["n"] if x*x+z*z <= n*n else 1 for x in axis] for z in axis]
    count = sum(v != 1 for row in indices for v in row)
    pitch = case["radius_nm"] * sqrt(pi/count)
    return dict(wavelength_nm=case["wavelength_nm"], angle_deg=case["angle_deg"],
                directions=case["directions"], indices=indices, pitch_nm=pitch)


def difference(a, b):
    fields = [abs(complex(*p["F"])-complex(*q["F"]))
              for p, q in zip(a["far_field"], b["far_field"])]
    return dict(max_complex=max(fields),
                **{k: a[k]-b[k] for k in ("extinction_nm", "scattering_nm", "absorption_nm")})


for n in (4, 8):
    model = grid(n)
    request = dict(model, task="open2d", pml_cells=3*n, padding_cells=5*n//4)
    diff, integral = [v["result"] for v in solve([request, dict(model, task="finite")])]
    assert diff["status"] == "converged"
    err = difference(diff, exact)
    print(json.dumps(dict(n=n, pitch_nm=model["pitch_nm"], fdfd_minus_exact=err,
                          integral_minus_exact=difference(integral, exact),
                          fdfd_minus_integral=difference(diff, integral),
                          discrete_balance_nm=diff["flux_balance_error_nm"],
                          continuum_balance_nm=diff["balance_error_nm"])))
    if n == 4:
        coarse = err
        options = [dict(rtol=1e-10), dict(pml_cells=8), dict(pml_cells=18),
                   dict(padding_cells=8), dict(pml_strength=4), dict(directions=16)]
        for change, response in zip(options, solve([dict(request, **c) for c in options])):
            test = response["result"]
            assert test["status"] == "converged"
            delta = test["scattering_nm"] - diff["scattering_nm"]
            print(json.dumps(dict(change=change, scattering_delta_nm=delta)))
            if "rtol" in change:
                assert abs(delta) < 1e-6
            if change.get("pml_cells") == 8:
                assert abs(delta) > 0.05
    else:
        assert abs(err["scattering_nm"]) < 0.3 and abs(err["absorption_nm"]) < 0.07
        assert abs(err["scattering_nm"]) < abs(coarse["scattering_nm"])/3
        assert abs(diff["flux_balance_error_nm"]) < 1e-6
        assert abs(diff["balance_error_nm"]) > 0.1
