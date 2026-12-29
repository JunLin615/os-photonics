"""Synthetic witness identifiability through a polarized illumination cone."""
import json
from math import cos, pi, radians, sin, sqrt

from os_photonics import solve
from robust_dichroic import candidate


def stack(h, low):
    model = candidate(500)["stack"]
    for layer in model["layers"]:
        layer["thickness_nm"] *= h if layer["material_id"] == "H" else low
    return model


def reference(specimen, wavelength, angle, pol):
    """Independent characteristic matrix for these real indices at 532 or 800 nm."""
    sx = sin(radians(angle))

    def admittance(n):
        q = sqrt(n*n - sx*sx)
        return q if pol == "s" else n*n/q

    e, h = 1, admittance(specimen["substrate_n"])
    for step in reversed(specimen["layers"]):
        n0 = 1.45 if step["index"] % 2 else 2.15
        n = n0 + {532: 0.0018, 800: -0.02*250/350}[wavelength]
        d = step["scale"]*125/sqrt(n0*n0 - 0.5)
        phase = 2*pi*d*sqrt(n*n-sx*sx)/wavelength
        c, s, y = cos(phase), -1j*sin(phase), admittance(n)
        e, h = c*e + s*h/y, s*y*e + c*h
    return abs((admittance(1)*e - h)/(admittance(1)*e + h))**2


def observation(specimen, split, w, angle, pol):
    return dict(id=specimen["id"], specimen=specimen["id"], instrument="ideal",
                source="synthetic characteristic matrix", kind="synthetic",
                quantity="R", split=split, sigma=0.0005,
                value=reference(specimen, w, angle, pol),
                samples=[dict(wavelength_nm=w, angle_deg=angle, polarization=pol, weight=1)])


def cone(model, n):
    lines = [dict(band="pump", wavelength_nm=532, stokes_W=[1, 1, 0, 0])]
    lines += [dict(band="signal", wavelength_nm=w, stokes_W=[0.125, 0, 0, 0])
              for w in range(550, 901, 50)]
    result = solve(dict(task="cone", source="synthetic", stack=model, lines=lines,
                        tilt_deg=45, half_angle_deg=5, edge_irradiance=0.25,
                        rings=n, azimuths=4*n, summary=True))["result"]
    assert all(abs(b["balance_error_W"]) < 1e-10 for b in result["bands"].values())
    return [result["bands"][k]["transmitted_W"] for k in ("pump", "signal")]


if __name__ == "__main__":
    factors = (0.99, 1, 1.01)
    designs = [stack(h, low) for h in factors for low in factors]
    witness = dict(id="H", source="synthetic", substrate_n=1.46,
                   layers=[dict(index=0, scale=0.95)])
    product = dict(id="part", source="synthetic", substrate_n=1.52,
                   layers=[dict(index=i, scale=1) for i in range(16)])
    rows = [observation(witness, "fit", 800, 0, "s"),
            observation(product, "holdout", 532, 50, "p")]
    report = solve(dict(task="calibrate", specimens=[witness, product], candidates=designs,
                        observations=rows, delta_chi2=1))["result"]
    assert sorted(report["retained"]) == [3, 4, 5]
    for item in report["scores"]:
        if item["index"] == 4:
            assert max(item["fit_chi2"], item["holdout_chi2"]) < 1e-16
        elif item["index"] in report["retained"]:
            assert item["holdout_chi2"] > 300
    for i in sorted(report["retained"]):
        coarse, fine = (cone(designs[i], n) for n in (2, 4))
        delta = max(abs(x-y) for x, y in zip(coarse, fine))
        assert delta < 0.0003
        leak, signal = fine
        assert (leak <= 0.042 and signal >= 0.700) == (i == 4)
        print(json.dumps(dict(low_scale=factors[i % 3], leakage_W=leak,
                              signal_W=signal, max_change_W=delta)))
