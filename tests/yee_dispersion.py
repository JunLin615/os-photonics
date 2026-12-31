"""Synthetic Lorentz pulse vs continuum RCWA, harmonic heat and discrete controls."""
from cmath import sqrt
from math import pi, cos, radians
from os_photonics import rcwa, solve

a = dict(n=1.1, lorentz=[[.22, 380, .4], [.1, 290, .3]], sigma_S_m=1400)
b = dict(n=1, lorentz=[[.3, 420, .5]])
air = dict(n=1)


def index(m, w):
    eps = m["n"]**2 + 1j*m.get("sigma_S_m", 0)*w*1e-9*376.730313668/(2*pi)
    for strength, resonance, gamma in m.get("lorentz", []):
        u = resonance/w
        eps += strength/(1-u*u-1j*gamma*u)
    z = sqrt(eps)
    return [z.real, z.imag]


for w, angle, width in [(480, 0, 640), (520, 15, 320)]:
    layers = [dict(thickness_nm=t, shift_nm=s, fill=width/640, ridge=m, groove=air)
              for t, s, m in [(80, -80, a), (120, 120, b)]]
    modal = [dict(thickness_nm=l["thickness_nm"], shift_nm=l["shift_nm"],
                  segments=[[width, index(l["ridge"], w)]] +
                  ([[640-width, 1]] if width < 640 else [])) for l in layers]
    for pol in "sp":
        case = dict(wavelength_nm=w, angle_deg=angle, period_nm=640, polarization=pol)
        # Segment starts at -P/2. Translate to match the binary ridge.
        ref = rcwa.solve(**case, layers=[dict(l, shift_nm=l["shift_nm"]+(640-width)/2)
                                          for l in modal],
                         harmonics=[8, 14], tolerance=.01, source="synthetic")["fine"]
        pulse = solve(dict(case, task="yee2d", layers=layers, spacing_nm=40,
                           cycles=18, harmonic_check=True))["result"]
        fine = pulse["fine"]
        diag = pulse["harmonic"]
        heat = solve(dict(case, task="harmonic", layers=layers, spacing_nm=20, courant=.68,
                          absorption=dict(source="synthetic", incident_W_m2=1000,
                                          length_y_m=.001, center_m=[0, 0, 0])))["result"]["absorption"]
        assert heat["cell_l1_error_W"] < 1e-17 and abs(heat["flux_error_W"]) < 1e-17
        for amount, frac in zip(heat["layer_W"], diag["lattice"]["layer_absorption"], strict=True):
            assert abs(amount/heat["incident_period_W"]-frac) < 1e-12
        err = max(abs(x-y) for x, y in zip(fine["layer_absorption"], ref["layer_absorption"], strict=True))
        orders = []
        for o in ref["orders"]:
            p = next(x for x in fine["orders"] if x["m"] == o["m"])
            q = abs(o["kz_over_k0"])/cos(radians(angle))
            t = complex(*o["amplitude"])*sqrt(q if pol == "p" else 1/q)
            if pol == "p" and o["side"] == "R":
                t *= -1
            orders.append(abs(t-complex(*p[o["side"].lower()])))
        window = diag["finite_window"]["max_change"]
        print(w, pol, pulse["status"], pulse["reasons"], fine["layer_absorption"],
              err, max(orders), window, heat["cell_l1_error_W"])
        assert window < (.035 if angle else 1e-8)
        assert max(orders) < .04 and err < .025
