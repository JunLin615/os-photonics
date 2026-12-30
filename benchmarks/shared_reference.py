"""Single-port ambiguity and difference-count bounds. #1110 comment 8227714559."""
import json
import numpy as np
from dark_port import field, design, study
from os_photonics.shared_reference import coincidence, assess


def evaluate(wave, basis, band, count, order):
    def get(w, dr, g):
        return field(w, dr, g, band, count, order)

    base, target = get(basis, 0, 0), get(basis, 0, .001)
    slope = (get(basis, .001, 0)-get(basis, -.001, 0))/.002
    modes = dict(total=base/np.linalg.norm(base), null=design(target=target, reject=[base]),
                 radius=design(target=target, reject=[base, slope]))
    for row, f in study(wave, basis, band, count, order):
        mode = modes[row["mode"]]
        def disks(g):
            for dr in (-.02, 0., .02):
                v = get(wave, dr, g)
                a = np.vdot(mode, v)
                yield a, abs(a)*.001+row["error"]*np.linalg.norm(v)
        a, b = list(disks(0.)), list(disks(.001))
        match = coincidence(a, b)
        for j, duration in enumerate((100, 1000)):
            result = assess(first=a, second=b, wavelength_nm=wave, reference_W=1e-15,
                            reference_error=.001, efficiency=.7, seconds=duration, dark_s=10)
            original = row["balanced"][j]
            if match is not None:
                assert result["upper"] == original["upper"] == .5
            yield dict(wave=wave, basis=basis, band=band, mode=row["mode"], error=row["error"],
                       seconds=duration, original=original, common=result, match=match), f


if __name__ == "__main__":
    for wave, basis in ((532, 532), (488, 532), (488, 488)):
        for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
            runs = [evaluate(wave, basis, band, *grid) for grid in ((16, 12), (24, 16))]
            scale = np.linalg.norm(field(wave, 0, 0, band, 24, 16))
            for (a, f), (b, g) in zip(*runs):
                shift = max(abs(f-g))/scale
                upper = [max(a[k]["upper"], b[k]["upper"]) for k in ("original", "common")]
                print(json.dumps(dict(**b, shift=shift, worst=upper,
                                      passed=bool(shift <= 1e-6 and min(upper) <= .05)), allow_nan=False))
