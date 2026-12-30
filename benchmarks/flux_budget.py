"""Standing-wave flux substitutions, #1110 comment 8228227017."""
import json
from itertools import product
import numpy as np
from os_photonics import session
from os_photonics.flux_budget import decompose
from os_photonics.cylindrical_recoil import amplitudes
from graded_spatial import prepare, independent, SHIFT, K, R, record
from radial_reference import reference


def experiment(run, n, d, axis, transverse):
    frame, ref, _, sphere, solve, sites, points, eps, field, u = prepare(
        run, n, d, axis, transverse)
    x, y, z = frame
    azimuth = np.cross(np.eye(3)[np.argmin(abs(z))], z)
    azimuth /= np.linalg.norm(azimuth)
    phase = azimuth@(x+1j*y)

    def project(vol):
        p = field*(vol*(eps-1)/(4*np.pi))[:, None]
        return [dict(center_nm=r, moment_nm3=np.column_stack((a.real, a.imag)))
                for r, a in zip(points, p)]

    incident = np.exp(1j*K*(points@z))
    drive = np.stack([incident, 1j*incident.conj()])
    samples = dict(sampling=project(independent(n, sites)), fill=project(u))
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = solve()
        np.testing.assert_array_equal(points, [p["center_nm"] for p in out["moments"]])
        control = record(out["moments"], frame, out["absorption_nm2"]*1e-15, ref)
        budgets = []
        for order in (12, 20):
            states = {}
            for key, moments in dict(samples, field=out["moments"]).items():
                m, mu, w, f = amplitudes(moments=moments, wavelength_nm=532, direction=z,
                                         nodes=order, cutoff=order)
                if not states:
                    exact = reference(532, R, d, order=16, angles_deg=np.rad2deg(np.arccos(mu)))
                    s1, s2 = exact["amplitude"].T
                    base = np.zeros_like(f)
                    base[:, order+1] = np.column_stack([s2, 1j*s1])*phase*1j/(K*np.sqrt(2))
                    states["continuum"] = (exact["ext"]*1e-15, base)
                p = np.array([item["moment_nm3"] for item in moments])@np.array([1, 1j])
                ext = 4*np.pi*K*1e-15*(drive.conj()@(p@(x-1j*y)/np.sqrt(2))).imag
                states[key] = (ext, f)
            result = decompose(m=m, mu=mu, weights=w, spin=1, irradiance_W_m2=1000,
                               wavelength_nm=532, states=states)
            budgets.append(result)
        values = result["values"]
        assert np.all(abs(values[0]-ref) <= SHIFT)
        assert np.all(abs(values[-1]-control["values"]) <= SHIFT)
        yield dict(n=n, axis=axis, d=d, model=name, control=control, budget=result,
                   shift=values-budgets[0]["values"])


if __name__ == "__main__":
    with session() as run:
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                        ([1, 2, 3], [2, -1, 0])]:
            for n, d in product((6, 7, 8), (-.001, .001)):
                for row in experiment(run, n, d, axis, x):
                    print(json.dumps(row, default=lambda v: v.tolist(), allow_nan=False), flush=True)
