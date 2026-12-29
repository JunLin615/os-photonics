"""Identical total absorption, different temperature under phase reversal."""
import json
from math import prod
from os_photonics import solve
from os_photonics.subcell import quarter_grid
from os_physics import solve as thermal


def temperature(heat):
    handoff = quarter_grid(heat)
    grid = handoff["grid"]
    nx, _, nz = grid["shape"]
    dx, length, dz = grid["spacing_m"]
    watts = [q*prod(grid["spacing_m"]) for q in grid["generation_W_m3"]]
    total = sum(watts)
    moment = sum(w*dx*(i % nx+.5) for i, w in enumerate(watts))
    centered = sum(w*dx*(2*(i % (nx//2))+1) for i, w in enumerate(heat["power_W"]))
    assert abs(moment-centered-handoff["moment_change_W_m"][0]) < 1e-10*moment
    grid.update(k_W_mK=1., faces={"x-": dict(temperature_K=300.)})
    result = thermal(dict(kind="thermal", grid=grid))
    assert abs(sum(result["environment_W"])/total-1) < 1e-6
    rise = sum(t-300 for t in result["temperature_K"][nx-1::nx])/nz
    # Integrated through-depth conduction with one isothermal face.
    assert abs(rise-moment/(length*dz*nz)) < 1e-8
    return dict(absorbed_W=total, rise_K=rise, centroid_nm=moment/total*1e9,
                cell_center_bias_K=(centered-moment)/(length*dz*nz))


base = solve(dict(task="examples"))["linefocus"]
for pol in ("TE", "TM"):
    for scale in (1, 2):
        row = [v for v in [[1.3, .04], 1, 1, [1.3, .04]] for _ in range(scale)]
        device = dict(wavelength_nm=532, pitch_nm=30/scale, indices=[row]*scale,
                      padding_cells=6*scale, pml_cells=12*scale, polarization=pol)
        cases = [dict(base, device=device, pupil=[
            dict(range_deg=[-45, 0], amplitude=[1, 0]),
            dict(range_deg=[0, 45], amplitude=[0, sign])]) for sign in (1, -1)]
        first, second = [temperature(o["result"]["heat"]) for o in solve(cases)]
        assert abs(first["absorbed_W"]/second["absorbed_W"]-1) < 1e-6
        assert abs(first["centroid_nm"]+second["centroid_nm"]-120) < 1e-4
        assert first["rise_K"] < second["rise_K"]
        print(json.dumps(dict(line_heat=pol, scale=scale, plus=first, minus=second)))
