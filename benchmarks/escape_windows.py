"""Uniform plate, many windows via linear correlations. #7 8236748255."""
from itertools import product
import json
import numpy as np
from escape_slit import LINES, metrics, spectrum
from os_photonics.slit_flux import integrate, windows


CASES = list(product((0, 5000), (2000, 10000, 30000, 100000, 300000, 1000000)))


def scan(line, depth, waist, n):
    v, dv, f, _ = spectrum(line, depth, waist, n)
    centers, widths = zip(*CASES)
    result = windows(wavelength_nm=line[0], dv=dv, amplitudes=f,
                     centers_nm=centers, widths_nm=widths)
    for i, (center, width) in enumerate(CASES):
        if width == 2000:
            reference = integrate(wavelength_nm=line[0], v=v, amplitudes=f,
                                  center_nm=center, width_nm=width, order=32)
            assert abs(result[i]-reference) <= 1e-10
    return result


def study():
    for depth, waist in product((500000, 500381.30, 499731), (500, 5000, 50000)):
        coarse, fine = [np.array([scan(line, depth, waist, n) for line in LINES]).T
                        for n in (16384, 32768)]
        for (center, width), a, b in zip(CASES, coarse, fine):
            gap = float(abs(b-a).max())
            row = metrics(b.tolist())
            yield dict(depth_nm=depth, waist_nm=waist, center_nm=center, width_nm=width,
                       gap=gap, status="unresolved" if gap > 1e-5 else "within" if
                       row["share"] <= .08 and row["signal"] >= .70 else "outside", **row)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
