"""TE/TM cylinder in vacuum. Separate geometry, operator and boundary effects."""
import json
from math import pi, sqrt
from os_photonics import solve

case = solve(dict(task="examples"))["cylinder"]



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


def run(pol, n, coarse):
    key, unit = ("Ey", "E_V_m") if pol == "TE" else ("Hy", "H_A_m")
    model = grid(n)
    coords = [(i+0.5-n/2)*model["pitch_nm"] for i in range(n)]
    device = dict(case, polarization=pol, radial_nodes=16,
                  points_nm=[[x, z] for z in coords for x in coords])
    exact = solve(device)["result"]
    assert abs(exact["area_absorption_nm"]-exact["absorption_nm"]) < 1e-9
    request = dict(model, polarization=pol, task="open2d", pml_cells=3*n, padding_cells=5*n//4)
    diff = solve(request)["result"]
    assert diff["status"] == "converged"
    err = difference(diff, exact)
    fields = [complex(*v) for row in diff[key] for v in row]
    residual = [abs(f-complex(*p[unit][1])) for f, p in zip(fields, exact["points"])]
    rms = sqrt(sum(d*d for d in residual)/len(residual))
    output = dict(n=n, polarization=pol, pitch_nm=model["pitch_nm"], fdfd_minus_exact=err,
                  field_rms=rms, field_max=max(residual),
                  discrete_balance_nm=diff["flux_balance_error_nm"],
                  continuum_balance_nm=diff["balance_error_nm"])
    integral = solve(dict(model, polarization=pol, task="finite"))["result"]
    output.update(integral_minus_exact=difference(integral, exact),
                  fdfd_minus_integral=difference(diff, integral))
    if pol == "TM" and n == 8:
        assert output["integral_minus_exact"]["max_complex"] < 0.01
        assert abs(output["integral_minus_exact"]["absorption_nm"]) < 0.013
    print(json.dumps(output))
    if n == 4:
        options = [dict(rtol=1e-10), dict(pml_cells=8), dict(pml_cells=18),
                   dict(padding_cells=8), dict(pml_strength=4), dict(directions=16)]
        for change, response in zip(options, solve([dict(request, **c) for c in options])):
            test = response["result"]
            assert test["status"] == "converged"
            delta = test["scattering_nm"] - diff["scattering_nm"]
            print(json.dumps(dict(polarization=pol, change=change, scattering_delta_nm=delta)))
            if "rtol" in change:
                assert abs(delta) < 1e-6
            if change.get("pml_cells") == 8:
                assert abs(delta) > (0.05 if pol == "TE" else 0.004)
    else:
        scatter, absorb, ratio = (0.3, 0.07, 0.34) if pol == "TE" else (0.36, 0.31, 0.53)
        assert abs(err["scattering_nm"]) < scatter and abs(err["absorption_nm"]) < absorb
        assert abs(err["scattering_nm"]) < abs(coarse["fdfd_minus_exact"]["scattering_nm"])*ratio
        assert rms < coarse["field_rms"]/2 and rms < 0.006
        assert err["max_complex"] < coarse["fdfd_minus_exact"]["max_complex"]
        assert abs(diff["flux_balance_error_nm"]) < 1e-6
        assert abs(diff["balance_error_nm"]) > (0.1 if pol == "TE" else 0.02)
    return output


for polarization in ("TE", "TM"):
    run(polarization, 8, run(polarization, 4, None))


# Preserve actual straight interfaces under refinement. The L shape
# lacks rotational symmetry and has only one absorbing region.
for pol in ("TE", "TM"):
    errors = []
    for multiple in (1, 2, 3):
        shape = [[1.4, [1.3, 0.07], 1], [1.4, 1, 1]]
        indices = [[v for v in row for _ in range(multiple)] for row in shape for _ in range(multiple)]
        problem = dict(indices=indices, pitch_nm=40/multiple, angle_deg=27,
                       wavelength_nm=532, directions=64, polarization=pol)
        a, b = [r["result"] for r in solve([
            dict(problem, task="finite"),
            dict(problem, task="open2d", pml_cells=9*multiple, padding_cells=4*multiple)])]
        assert b["status"] == "converged"
        assert abs(a["balance_error_nm"]) < 1e-10
        delta = difference(a, b)
        errors.append(delta["max_complex"])
        print(json.dumps(dict(l_shape=pol, pitch_nm=problem["pitch_nm"], integral_minus_pml=delta)))
    assert errors[2] < errors[1] < errors[0] and errors[2] < 0.007
