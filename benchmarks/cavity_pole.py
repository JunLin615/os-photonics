"""Can a passive single pole describe a finite multilayer cavity?"""
from cmath import cos, sin
import json
from math import pi
from os_photonics import solve

mirror = [2.3, 1.45]*8
real = mirror + [1] + mirror[::-1]
layers = [dict(n=[n, 1e-4], thickness_nm=500 if n == 1 else 250/n) for n in real]


def analytic(w):
    # Independent E,H characteristic matrix from output to input.
    # Bounded for this short weakly absorbing example.
    e, h = 1, 1
    for layer in reversed(layers):
        n = complex(*layer["n"])
        phase = 2*pi*n*layer["thickness_nm"]/w
        e, h = cos(phase)*e-1j*sin(phase)*h/n, cos(phase)*h-1j*n*sin(phase)*e
    return 2/(e+h)


def half(side):
    low, high = 0, 0.4
    target = abs(analytic(1000))**2/2
    assert abs(analytic(1000+side*high))**2 < target
    for _ in range(38):
        mid = (low+high)/2
        if abs(analytic(1000+side*mid))**2 > target:
            low = mid
        else:
            high = mid
    return 1000+side*high


width_Q = 1/(1000*(1/half(-1)-1/half(1)))
for step in (0.03, 0.05):
    points = [1000+step*x for x in (-5, -2, -1, 0, 1, 2, 5, -3, -0.5, 0.5, 3)]
    ports = [r["result"] for r in solve([
        dict(task="filmports", wavelength_nm=w, layers=layers, substrate_n=1, polarization="s")
        for w in points])]
    rows = [dict(wavelength_nm=w, S=p["S"]) for w, p in zip(points, ports)]
    for w, p in zip(points, ports):
        assert abs(complex(*p["S"][1][0])-analytic(w)) < 1e-10
    probe = [1000+step*x for x in (-4, -0.75, 0.75, 4)]
    request = dict(task="polefit", source="synthetic cavity, tangential s", kind="calculated",
                   channels=["L", "R"], reference_planes_nm=ports[0]["reference_planes_nm"],
                   samples=rows[:7], holdout=rows[7:], wavelengths_nm=probe, atol=0.005)
    result = solve(request)["result"]
    if step == 0.03:
        assert result["status"] == "accepted"
        assert abs(result["model"]["Q"]/width_Q-1) < 0.005
        for p in result["predictions"]:
            assert abs(complex(*p["S"][1][0])-analytic(p["wavelength_nm"])) < 0.001
    else:
        assert result["reason"] == "passivity_active" and not result["predictions"]
    print(json.dumps(dict(step_nm=step, status=result["status"], width_Q=width_Q,
                          pole_Q=(result.get("model") or {}).get("Q"), passivity=result["passivity"],
                          holdout=max(p["error_F"] for p in result["holdout_errors"]))))
