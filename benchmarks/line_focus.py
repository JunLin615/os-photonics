"""Independent focused-cylinder power reference from angular harmonics."""
import json
from math import cos, sin, sqrt, pi
from os_photonics import solve


def reference(pol, sign=0):
    # The top-hat angular spectrum has known Fourier moments.
    # Integrate each incident direction analytically before forming power.
    orders = solve(dict(task="cylinder", wavelength_nm=532, radius_nm=80,
                        n=[1.5, .04], polarization=pol))["result"]["orders"]
    half = pi/4
    coeff = [sqrt(2*half) if not m else 2*sin(m*half)/(m*sqrt(2*half))
             for m in range(len(orders))]
    norm = sqrt(1+sign**2)
    coeff = [c*(1+sign*(-1)**m)/norm for m,c in enumerate(coeff)]
    absorption = sum(o["absorption_nm"]*c*c for o, c in zip(orders, coeff))/532
    scattering = sum(o["scattering_nm"]*c*c for o, c in zip(orders, coeff))/532

    def integrate(n):
        limit = pi/9
        def density(angle):
            field = 1/(sqrt(2*half)*norm)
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

    # Opposed illumination projects even or odd cylinder harmonics.
    # Check the finite-radius node case separately from the single cell.
    parity = []
    for sign in (1,-1):
        prediction = reference(pol,sign)
        parity.append(prediction)
        pupil = [dict(range_deg=[-45,45],amplitude=[sign,0])]
        out = solve(dict(base,device=device,panels=128,opposed_pupil=pupil))["result"]
        assert out["status"]=="converged" and abs(out["flux_balance_error_W"])<1e-11
        assert abs(out["forward_out_W"]-out["backward_out_W"])<1e-10
        delta = [out[key]/base["power_W"]-v for key,v in zip(channels,prediction)]
        assert max(map(abs,delta))<.006
        print(json.dumps(dict(opposed_cylinder=pol,sign=sign,n=n,
                              reference=prediction,delta=delta,
                              balance_error_W=out["balance_error_W"])))
    for j in (0,1):
        assert abs(sum(v[j] for v in parity)/2-expected[j])<1e-13
