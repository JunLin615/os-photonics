"""Independent Fourier integration and fixed-dipole tails. #1110 comment 8236689654."""
from itertools import product
import json
import numpy as np
from os_photonics.cylindrical_recoil import amplitudes, axial_tail, winding_increment
from jones_fourfold_hybrid import AXES, PHASE, W, SHIFT, fields, phase_bounds, session

KEYS = ("axial_N", "torque_Nm", "net_W", "other_W")
CUTS = (4, 8, 12, 20)


def direct(points, moments, z, transverse, intervals):
    """Project summed Cartesian radiation on local tangent vectors before FFT."""
    x = np.array(transverse)/np.linalg.norm(transverse)
    frame = np.stack([x, np.cross(z, x), z])
    k = 2*np.pi/W
    u = np.cos(np.linspace(0, np.pi, intervals+1))
    j = np.arange(intervals+1)
    integral = np.zeros_like(u)
    integral[::2] = 2/(1.-j[::2]**2)
    weights = np.linalg.solve(np.polynomial.chebyshev.chebvander(u, intervals).T, integral)
    count = 2*intervals+1
    phi = np.arange(count)*(2*np.pi/count)
    c, s = np.cos(phi), np.sin(phi)
    m = np.arange(-20, 21)
    m = m[(m % 2 == 1) & (abs(m) > 1)]
    density = []
    for mu in u:
        rho = np.sqrt(1-mu*mu)
        rays = np.column_stack([rho*c, rho*s, mu+0*c])@frame
        tangent = np.stack([np.column_stack([mu*c, mu*s, 0*c-rho]),
                            np.column_stack([-s, c, 0*c])], axis=1)@frame
        far = k*k*(np.exp(-1j*k*(rays@points.T))@moments)
        projected = np.einsum("itd,id->it", tangent, far)
        modes = np.fft.fft(projected, axis=0)[m]/count
        density.append(np.sum(abs(modes)**2, axis=1))
    scaled = 2*np.pi*1e-15*np.array(density)
    power = weights@scaled
    return [-(weights*u)@scaled.sum(axis=1)/299792458, -m@power/(299792458*k*1e9),
            -power.sum(), power.sum()]


def trial(axis, x, n, points, direction, plus, minus):
    args = dict(irradiance_W_m2=1000, wavelength_nm=W, direction=direction)
    estimates = {c: [] for c in CUTS}
    checks = {j: [] for j in (32, 48)}
    tails = {}
    for c in CUTS:
        row = axial_tail(**args, points_nm=points, forward_nm3=plus, reverse_nm3=minus, cutoff=c)
        tails[c] = [row[k] for k in KEYS]
    for phase in PHASE:
        p = plus+np.exp(1j*phase)*minus
        moments = [dict(center_nm=r, moment_nm3=np.c_[v.real, v.imag]) for r, v in zip(points, p)]
        m, mu, w, f = amplitudes(moments=moments, wavelength_nm=W, direction=direction,
                                 nodes=20, cutoff=20)
        density = 1e-15*np.sum(abs(f)**2, axis=2)
        for c in CUTS:
            pick = (abs(m) <= c) & (abs(m) > 1) & (m % 2 == 1)
            power = w@density[:, pick]
            first = (w*mu)@density[:, pick].sum(axis=1)
            estimates[c].append([-first/299792458, -m[pick]@power/(299792458*2*np.pi*1e9/W),
                                 -power.sum(), power.sum()])
        a = winding_increment(**args, nodes=20, cutoff=20, winding=4, paired=True,
                              difference_moments=moments)
        assert np.all(abs(np.array(estimates[20][-1])-[a[k] for k in KEYS]) <= SHIFT)
        for j in checks:
            checks[j].append(direct(points, p, direction, x, j))

    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        target = phase_bounds(estimates[20], center, width)

        def difference(rows):
            return abs(phase_bounds(rows, center, width)-target).max(axis=0)

        discrepancy = np.array([difference(rows) for rows in checks.values()])
        yield dict(axis=axis, transverse=x, n=n, center_rad=center, half_width_rad=width,
                   keys=KEYS, fourier_error=discrepancy.tolist(),
                   consistent=(discrepancy <= SHIFT).all(axis=1).tolist(),
                   changes={c: difference(estimates[c]).tolist() for c in CUTS[:-1]},
                   tails=tails, within={c: bool(np.all(tails[c] <= SHIFT)) for c in CUTS})


if __name__ == "__main__":
    with session() as worker:
        for axis, x in AXES:
            for n in (6, 7, 8):
                a, b = fields(worker, n, axis, x)
                np.testing.assert_array_equal(a["points"], b["points"])
                for row in trial(axis, x, n, a["points"], a["direction"],
                                 a["plus"]-b["plus"], a["minus"]-b["minus"]):
                    print(json.dumps(row, allow_nan=False))
