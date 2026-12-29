"""Synthetic reflected phase and a prescribed HE11 trace. No facet solve."""
import cmath
import json
import math
import runpy
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline
from os_physics import solve as mechanics
from os_photonics import solve

NM = 633.
B = 25.1863
A = 4*math.pi*B/NM


def scalar(n, a):
    # Direct radial area integral, rho = r/w. Tail beyond 5w is exp(-50).
    x, wt = np.polynomial.legendre.leggauss(n)
    rho = (x+1)*2.5
    weights = 2.5*wt*4*rho*np.exp(-2*rho**2)
    assert abs(sum(weights)-1) < 1e-10
    return complex(weights @ np.exp(1j*a*(2*rho**2-1)))


def pair(z):
    return [z.real, z.imag]


def port(n, sign=None, piston=False):
    # Prescribed Gaussian transverse trace in the fiber plane. Split at core.
    w, radius = 2050., 1700.
    xi, wt = np.polynomial.legendre.leggauss(n)
    samples = []
    for lo, hi in ((0, radius), (radius, 6*w)):
        for r, dr in zip(lo+(xi+1)*(hi-lo)/2, wt*(hi-lo)/2):
            phase = A if piston else sign*A*(2*(r/w)**2-1)
            e = cmath.exp(-(r/w)**2+1j*phase)
            for j in range(8):
                xy = r*cmath.exp(2j*math.pi*j/8)
                samples.append(dict(point_nm=pair(xy), weight_nm2=float(r*dr*math.pi/4),
                                    E_V_m=[pair(e), [0, 0]],
                                    H_A_m=[[0, 0], pair(e/376.730313668)]))
    return dict(task="fiberport", source="synthetic Gaussian trace", samples=samples,
                wavelength_nm=NM, n_core=1.45, n_clad=1.444, radius_nm=radius)


def vector(n):
    flat, plus, minus, piston = [row["result"] for row in solve(
        [port(n, s) for s in (0, 1, -1)] + [port(n, piston=True)])]
    for r in (plus, minus, piston):
        assert abs(r["input_net_W"]/flat["input_net_W"]-1) < 1e-12
    def relative(row):
        return complex(*row["forward"][0])/complex(*flat["forward"][0])
    z = relative(plus)
    assert abs(relative(minus)-z.conjugate()) < 1e-12
    assert abs(relative(piston)-cmath.exp(1j*A)) < 1e-12
    return dict(forward_ratio=pair(z), power_ratio=plus["forward_W"]/flat["forward_W"],
                input_W=flat["input_net_W"], modal_window_W=flat["modal_window_W"])


def surface(make, cells):
    case = make(12)
    case["parts"]["plate"]["shape"] = [cells, cells, 2]
    case["mirrors"] = {"full": NM*1e-9}
    out = mechanics(case)
    face = out["anchors"]["full"]
    assert face["mirror"]["normal"] == [0, 0, 1]
    xyz = np.array(face["points_m"])
    assert np.allclose(xyz[:, 2], .002, atol=1e-14, rtol=0)
    dz = np.array(out["fields"]["structure"]["displacement_m"])[face["nodes"], 2]
    grid = np.linspace(0, .01, cells+1)
    ix = np.lexsort((xyz[:, 1], xyz[:, 0]))
    points = np.array([(x, y) for x in grid for y in grid])
    np.testing.assert_allclose(xyz[ix, :2], points, atol=1e-14, rtol=0)
    opd = -2*dz[ix].reshape(len(grid), len(grid))
    assert np.isfinite(opd).all()
    return grid, opd, face["mirror"]["piston_m"]


def reflected(surface, n):
    x, w = np.polynomial.legendre.leggauss(n)
    t = .005*(x+1)
    # Full square 10 mm face, centered w=4 mm intensity radius.
    weights = .005*w*np.exp(-2*((t-.005)/.004)**2)
    phase = np.exp(2j*math.pi*surface(t, t)/(NM*1e-9))
    return complex(weights @ phase @ weights / weights.sum()**2)


def clipped_port(surface, n):
    """Ideal scaled image of the square, x-polarized prescribed trace."""
    xi, weights = np.polynomial.legendre.leggauss(n)
    w, radius = 2050., 1700.
    samples = [[], []]
    # Integrate each octant to the exact boundary, splitting at the core.
    for sector in range(8):
        for v, dv in zip(xi, weights):
            angle = (2*sector+1+v)*math.pi/8
            ca, sa = math.cos(angle), math.sin(angle)
            outer = 1.25*w/max(abs(ca), abs(sa))
            for lo, hi in ((0, radius), (radius, outer)):
                for u, du in zip(xi, weights):
                    r = lo+(1+u)*(hi-lo)/2
                    x, y = r*ca, r*sa
                    phase = 2*math.pi*float(surface.ev(.005+.004*x/w, .005+.004*y/w))/(NM*1e-9)
                    area = float(r*du*dv*(hi-lo)*math.pi/16)
                    for j in (0, 1):
                        e = cmath.exp(-(r/w)**2+1j*j*phase)
                        samples[j].append(dict(point_nm=[float(x), float(y)], weight_nm2=area,
                            E_V_m=[pair(e), [0, 0]], H_A_m=[[0, 0], pair(e/376.730313668)]))
    flat, curved = [r["result"] for r in solve([
        dict(task="fiberport", source="synthetic square relay", samples=s,
             wavelength_nm=NM, n_core=1.45, n_clad=1.444, radius_nm=radius) for s in samples])]
    assert abs(flat["input_net_W"]/curved["input_net_W"]-1) < 1e-12
    z = complex(*curved["forward"][0])/complex(*flat["forward"][0])
    through = flat["input_net_W"]/(math.pi*(w*1e-9)**2/(4*376.730313668))
    return dict(relative_amplitude=pair(z), power_ratio=curved["forward_W"]/flat["forward_W"],
                through=through, modal_window_W=flat["modal_window_W"])


def exchange(root):
    make = runpy.run_path(str(root/"benchmarks"/"mirror_beam.py"))["model"]
    x, p, piston = surface(make, 2)
    fit = RectBivariateSpline(x, x, p, kx=2, ky=2)
    y, q, _ = surface(make, 4)
    err = abs(fit(y, y)-q)
    held = np.ones_like(q, dtype=bool)
    held[::2, ::2] = False
    assert err[held].max() < 1e-10
    assert abs(fit.integral(0, .01, 0, .01)/.01**2-piston) < 1e-10
    # Independently known curvature alpha*dT/dz = .005 / m.
    expected = .005*((y[:, None]-.005)**2+(y[None, :]-.005)**2)
    assert np.max(abs(q-q[2, 2]-expected)) < 1e-10
    z = reflected(fit, 32)
    delta = abs(z-reflected(fit, 16))
    assert delta < 1e-8
    coarse, fine = clipped_port(fit, 6), clipped_port(fit, 10)
    print(json.dumps(dict(square_trace=[coarse, fine])))
    assert abs(fine["through"]-math.erf(math.sqrt(2)*.005/.004)**2) < 1e-8
    assert abs(coarse["power_ratio"]-fine["power_ratio"]) < 1e-5
    return dict(grid_m=x.tolist(), opd_m=p.tolist(), heldout_max_m=float(err[held].max()),
                through=math.erf(math.sqrt(2)*.005/.004)**2, amplitude=pair(z),
                relative_power=abs(z)**2, quadrature_delta=delta)


if __name__ == "__main__":
    exact = cmath.exp(-1j*A)/(1-1j*A)
    numerical = scalar(64, A)
    assert abs(numerical-exact) < 1e-12
    assert abs(scalar(32, A)-numerical) < 1e-9
    assert abs(scalar(64, -A)-numerical.conjugate()) < 1e-12
    assert abs(abs(numerical)**2-.8) < 1e-6
    print(json.dumps(dict(scalar=pair(numerical), power=abs(numerical)**2,
                          mistaken_power=abs(scalar(64, A/2))**2)))
    coarse, fine = vector(16), vector(32)
    print(json.dumps(dict(coarse=coarse, fine=fine)))
    assert abs(fine["power_ratio"]-coarse["power_ratio"]) < 1e-6
    print(json.dumps(exchange(Path(sys.argv[1]))))
