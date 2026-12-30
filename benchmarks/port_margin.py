"""Held radii for coherent receiver design. Synthetic #1110 comment 8227769906."""
import json
import numpy as np
from os_photonics.port_margin import design
from os_photonics.dark_port import design as null
from os_photonics.shared_reference import assess
from dark_port import field

TRAIN = (-.02, 0., .02)
ALL = TRAIN+(-.015, -.005, .005, .015)


def study(wave, basis, band, count, order, corrective=False):
    def get(w, dr, g):
        return field(w, dr, g, band, count, order)

    base, target = get(basis, 0, 0), get(basis, 0, .001)
    slope = (get(basis, .001, 0)-get(basis, -.001, 0))/.002
    scale = np.linalg.norm(base)
    for error in (0., 1e-5):
        train = [[get(basis, dr, g) for dr in TRAIN] for g in (0, .001)]
        fit = design(first=train[0], second=train[1], reject=base, gain_error=.001,
                     field_error=error, iterations=256, corrective=corrective)
        for label, v in (("null", null(target=target, reject=[base])),
                         ("radius", null(target=target, reject=[base, slope])), ("margin", fit["mode"])):
            row = dict(wave=wave, basis=basis, band=band, error=error, method=label,
                       lower=fit["lower"]/scale, upper=fit["upper"]/scale, iterations=fit["iterations"])
            if v is None:
                yield row, None
                continue

            def disk(f):
                z = np.vdot(v, f)
                return z, abs(z)*.001+np.linalg.norm(f)*error

            def gap(a, b):
                return min(z.real-r for z, r in b)-max(z.real+r for z, r in a)

            bound = gap(*[[disk(f) for f in group] for group in train])/scale
            if label == "margin":
                assert abs(bound-row["lower"]) <= 1e-12
            results = {}
            for name, radii in (("training", TRAIN), ("all", ALL)):
                a, b = [[disk(get(wave, dr, g)) for dr in radii] for g in (0., .001)]
                risks = [assess(first=a, second=b, wavelength_nm=wave, efficiency=.7, dark_s=10,
                                seconds=s, reference_W=1e-15, reference_error=.001) for s in (100, 1000)]
                results[name] = dict(gap=gap(a, b)/scale, tests=risks)
            yield dict(**row, design_gap=bound, **results), np.array([z for z, _ in a+b])/scale


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--corrective", action="store_true")
    args = parser.parse_args()
    for wave, basis in ((532, 532), (488, 532), (488, 488)):
        for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
            runs = [study(wave, basis, band, *grid, corrective=args.corrective) for grid in ((16, 12), (24, 16))]
            for (a, f), (b, g) in zip(*runs):
                shift = None if f is None or g is None else float(max(abs(f-g)))
                for name in ("training", "all"):
                    b[name+"_pass"] = [bool(shift is not None and shift <= 1e-6 and
                        max(v[name]["tests"][j]["upper"] for v in (a, b)) <= .05) for j in (0, 1)]
                print(json.dumps(dict(**b, shift=shift, corrective=args.corrective), allow_nan=False))
