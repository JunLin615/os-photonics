"""Null uniform sphere modes before detection. Synthetic, #1110 comment 8227633997."""
import json
from functools import lru_cache
import numpy as np
from os_photonics.dark_port import design, powers, threshold, balanced, difference_test
from radial_reference import reference

R = 142.08


@lru_cache(None)
def field(wave, dr, gradient, band, count, order):
    x, w = np.polynomial.legendre.leggauss(count)
    b, a = np.cos(np.deg2rad(band))
    u = (b+a)/2+x*(b-a)/2
    out = reference(wave, R+dr, gradient, order=order, angles_deg=np.rad2deg(np.arccos(u)))
    # Whole azimuth, x-polarized standing wave. sin² and cos² each integrate to pi.
    factor = np.sqrt(np.pi*1e-15*w*(b-a)/2)*1j*wave/(2*np.pi)
    return (out["amplitude"]*factor[:, None]).ravel()


def study(wave, basis, band, count, order):
    def get(w, dr, g):
        return field(w, dr, g, band, count, order)

    base = get(basis, 0, 0)
    target = get(basis, 0, .001)
    slope = (get(basis, .001, 0)-get(basis, -.001, 0))/.002
    modes = dict(total=None, null=design(target=target, reject=[base]),
                 radius=design(target=target, reject=[base, slope]))
    for name, mode in modes.items():
        leakage = abs(np.vdot(mode, base))/np.linalg.norm(base) if mode is not None else None
        for error in (0., 1e-5):
            data = {}
            amplitudes = []
            pairs = []
            receiver = base/np.linalg.norm(base) if mode is None else mode
            for dr in (-.02, 0., .02):
                ranges = []
                counts = []
                for g in (0., .001):
                    f = get(wave, dr, g)
                    amplitudes.append(np.linalg.norm(f) if mode is None else np.vdot(mode, f))
                    ranges.append(powers(field=f, mode=mode, gain_error=.001, field_error=error))
                    counts.append(balanced(field=f, mode=receiver, gain_error=.001, field_error=error,
                                           reference_W=1e-15, reference_error=.001))
                data[dr] = ranges
                pairs.append(counts)
            data["joint"] = [[min(v[i][0] for v in data.values()), max(v[i][1] for v in data.values())]
                             for i in (0, 1)]
            scores = {str(key): threshold(first_W=a, second_W=b, wavelength_nm=wave,
                                          efficiency=.7, seconds=100., dark_s=10.) for key, (a, b) in data.items()}
            ports = np.stack([np.min(np.asarray(pairs)[..., 0], axis=0),
                              np.max(np.asarray(pairs)[..., 1], axis=0)], axis=-1)
            tests = [difference_test(first_W=ports[0], second_W=ports[1], wavelength_nm=wave,
                                     efficiency=.7, seconds=t, dark_s=10.) for t in (100, 1000)]
            yield dict(balanced=tests, wave=wave, basis=basis, band=band, mode=name, error=error, leakage=leakage,
                       scores=scores), np.array(amplitudes)


if __name__ == "__main__":
    for wave, basis in ((532, 532), (488, 532), (488, 488)):
        for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
            coarse, fine = [study(wave, basis, band, *grid) for grid in ((16, 12), (24, 16))]
            scale = np.linalg.norm(field(wave, 0, 0, band, 24, 16))
            for (prev, a), (row, b) in zip(coarse, fine):
                shift = max(abs(a-b))/scale
                risk = max(prev["scores"]["joint"]["risk"], row["scores"]["joint"]["risk"])
                upper = [max(x["upper"], y["upper"]) for x, y in zip(prev["balanced"], row["balanced"])]
                print(json.dumps(dict(**row, shift=shift, worst_risk=risk, worst_upper=upper,
                                      passed=bool(shift <= 1e-6 and risk <= .05)), allow_nan=False), flush=True)
