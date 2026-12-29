"""Independent focused-cylinder power reference from angular harmonics."""
import json
from math import cos, sin, sqrt, pi
from os_photonics import solve


def reference(pol):
    # The top-hat angular spectrum has known Fourier moments.
    # Integrate each incident direction analytically before forming power.
    orders = solve(dict(task="cylinder", wavelength_nm=532, radius_nm=80,
                        n=[1.5, .04], polarization=pol))["result"]["orders"]
    half = pi/4
    coeff = [sqrt(2*half) if not m else 2*sin(m*half)/(m*sqrt(2*half))
             for m in range(len(orders))]
    absorption = sum(o["absorption_nm"]*c*c for o, c in zip(orders, coeff))/532
    scattering = sum(o["scattering_nm"]*c*c for o, c in zip(orders, coeff))/532

    def integrate(n):
        limit = pi/9
        def density(angle):
            field = 1/sqrt(2*half)
            for m, (o, c) in enumerate(zip(orders, coeff)):
                field += (2 if m else 1)*complex(*o["a"])*c*cos(m*angle)/pi
            return abs(field)**2
        return 2*limit*sum(density(limit*(i+.5)/n) for i in range(n))/n
    assert abs(integrate(256)-integrate(512)) < 1e-7
    return [absorption, scattering, integrate(512)]


base = solve(dict(task="examples"))["linefocus"]
for pol in ("TE", "TM"):
    expected = reference(pol)
    errors = []
    for n in (4, 8):
        device = dict(polarization=pol, wavelength_nm=532, pitch_nm=160/n,
                      disk=dict(n=[1.5, .04], shape_zx=[n, n], radius_nm=80),
                      padding_cells=n, pml_cells=2*n)
        out = solve(dict(base, device=device, panels=128))["result"]
        assert out["status"] == "converged" and abs(out["flux_balance_error_W"]) < 1e-11
        channels = ["absorbed_W", "scattered_W", "collected_W"]
        delta = [out[key]/base["power_W"]-v for key, v in zip(channels, expected)]
        errors.append(max(map(abs, delta)))
        print(json.dumps(dict(focused_cylinder=pol, n=n, reference=expected, delta=delta,
                              balance_error_W=out["balance_error_W"])))
    assert errors[1] < errors[0] and errors[1] < .01
