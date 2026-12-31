"""Synthetic offset, conducting multilayer. Compare pulse and modal solutions."""
from itertools import product
from math import sqrt, cos, radians

from os_photonics import rcwa, solve

air = dict(n=1)
a = dict(n=1.4, sigma_S_m=5000)
b = dict(n=1.2, sigma_S_m=1800)
layers = [
    dict(thickness_nm=80, shift_nm=-80, segments=[[200, a], [120, b], [320, air]]),
    dict(thickness_nm=40, shift_nm=120, segments=[[240, air], [400, b]]),
]
for angle, pol in product([0, 21, -21], 'sp'):
    case = dict(task="yee2d", wavelength_nm=480, period_nm=640, spacing_nm=40,
                angle_deg=angle, cycles=22, layers=layers, polarization=pol, harmonic_check=True)
    out = solve(case)["result"]
    modal = rcwa.solve(**out["equivalent_device"], polarization=pol,
                       harmonics=[9, 16], tolerance=.01, source="synthetic")
    ref = modal["fine"]
    fine = out["fine"]
    for g in (out["coarse"], fine, out["harmonic"]["lattice"]):
        assert len(g["layer_absorption"]) == 2
        assert abs(sum(g["layer_absorption"])-g["A"]) < 1e-12
    errors = [abs(x-y) for x, y in zip(fine["layer_absorption"], ref["layer_absorption"])]
    orders = []
    expected = {-1, 0, 1} if not angle else {0, -1 if angle > 0 else 1}
    assert {o["m"] for o in fine["orders"]} == expected
    assert len(ref["orders"]) == 2*len(fine["orders"]) == 2*len(expected)
    for o in ref["orders"]:
        p = next(x for x in fine["orders"] if x["m"] == o["m"])
        side = o["side"]
        assert abs(o["kx_over_k0"]-p["kx_over_k0"]) < 1e-14
        q = abs(o["kz_over_k0"])/cos(radians(angle))
        tangential = complex(*o["amplitude"])*sqrt(q if pol == "p" else 1/q)
        if pol == "p" and side == "R":
            tangential *= -1
        orders.extend([abs(tangential-complex(*p[side.lower()])), abs(o["power"]-p[side])])
    window = out["harmonic"]["finite_window"]["max_change"]
    print(angle, pol, out["status"], out["reasons"], fine["layer_absorption"],
          max(errors), max(orders), window, modal["max_change"])
    assert max(orders) < .025 and window < .025
    if not angle:
        assert max(errors) < .002
    else:
        assert out["status"] == "unresolved" and "space" in out["reasons"]
        assert abs(out["harmonic"]["lattice"]["discrete_balance_error"]) < 1e-11
        assert max(errors) < .01
