"""Synthetic interference between imposed harmonics and grid-induced leakage."""
import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import amplitudes
from os_photonics.graded_sidebands import derivative
from graded_spin import R, OMEGA, drive, geometry

N = 1.5+.01j
H = .001
ORDERS = [1, 4]


def product(w, a, b):
    return 1e-15*(w@np.sum((a.conj()*b).real, axis=2))


def continuum(radial, polar, azimuth, outgoing):
    m, _, w, field = derivative(radius_nm=R, wavelength_nm=532, core=N, edge=N,
                               spin=1, counter=1j, harmonics=ORDERS, radial=radial,
                               polar=polar, azimuth=azimuth, outgoing=outgoing)
    power = product(w, field, field)
    print("continuum m", m, "power slopes² W", power, "recoil Nm",
          ((1-m)*power).reshape(-1, 2).sum(axis=1)/OMEGA)
    return m, field, power


def trial(run, n, targets, fields, areas):
    case = geometry(n)
    sphere = case["sphere"]
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)

    def solve():
        moments = drive(run, case, False)[0]["moments"]
        m, _, w, F = amplitudes(moments=moments, wavelength_nm=532, direction=[0, 0, 1],
                                nodes=12, cutoff=20)
        # Rotate transverse reference from -y back to +x.
        return moments, m, w, F*(1j**m)[None, :, None]

    sites, m, w, base = solve()
    points = np.array([s["center_nm"] for s in sites])
    h = (points[:, 0]+1j*points[:, 1])/R
    background = product(w, base, base)[m != 1].sum()
    print("cells", n, "background W", background)
    for i, j in enumerate(ORDERS):
        values = []
        for d in (-H, H):
            sphere["site_indices"] = [dict(ijk=s["ijk"], n=[N.real+d*g, N.imag])
                                      for s, g in zip(sites, (h**j).real)]
            values.append(solve()[3])
        slope = (values[1]-values[0])/(2*H)
        channels = slice(2*i, 2*i+2)
        select = np.isin(m, targets[channels])
        signal = product(w, slope, slope)
        error = slope[:, select]-fields[:, channels]
        rel = np.sqrt(product(w, error, error)/areas[channels])
        bias = signal[select]/areas[channels]-1
        print("j", j, "field rel", rel, "power rel", bias, "pass", abs(bias) <= .05,
              "recoil Nm", (1-m)@signal/OMEGA)
        predicted = H**2*sum(areas[channels])
        for d, value in zip((-H, H), values):
            observed = product(w, value, value)[m != 1].sum()
            cross = 2*d*product(w, base, slope)[m != 1].sum()
            print("d", d, "predicted observed cross remainder W", predicted, observed,
                  cross, observed-background-cross-predicted, "pass", abs(observed-predicted) <= 1e-17)


if __name__ == "__main__":
    coarse = continuum(6, 8, 15, 8)[2]
    result = continuum(8, 10, 19, 12)
    print("refinement", coarse/result[2]-1)
    if not np.all(abs(coarse/result[2]-1) <= 1e-4):
        raise ArithmeticError("reference unresolved")
    with session() as run:
        for n in (6, 7, 8):
            trial(run, n, *result)
