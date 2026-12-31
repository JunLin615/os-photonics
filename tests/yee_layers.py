"""Synthetic offset, conducting multilayer. Compare pulse and modal solutions."""
from math import sqrt

from os_photonics import rcwa, solve

air = dict(n=1)
a = dict(n=1.4, sigma_S_m=5000)
b = dict(n=1.2, sigma_S_m=1800)
layers = [
    dict(thickness_nm=80, shift_nm=-80, segments=[[200, a], [120, b], [320, air]]),
    dict(thickness_nm=40, shift_nm=120, segments=[[240, air], [400, b]]),
]
for pol in "sp":
    case = dict(task="yee2d", wavelength_nm=480, period_nm=640, spacing_nm=40,
                cycles=22, layers=layers, polarization=pol, harmonic_check=True)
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
    assert len(ref["orders"]) == 2*len(fine["orders"]) == 6
    for o in ref["orders"]:
        p = next(x for x in fine["orders"] if x["m"] == o["m"])
        side = o["side"]
        q = abs(o["kz_over_k0"])
        tangential = complex(*o["amplitude"])*sqrt(q if pol == "p" else 1/q)
        if pol == "p" and side == "R":
            tangential *= -1
        orders.extend([abs(tangential-complex(*p[side.lower()])), abs(o["power"]-p[side])])
    window = out["harmonic"]["finite_window"]["max_change"]
    print(pol, out["status"], out["reasons"], fine["layer_absorption"],
          max(errors), max(orders), window, modal["max_change"])
    assert max(errors) < .002 and max(orders) < .025 and window < .025
