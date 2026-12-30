"""Omitted flux sensitivity. #7 8236890991."""
from itertools import product
import json
import numpy as np
from os_photonics.slit_flux import windows
from os_photonics.angular_cutoff import bound
from escape_slit import spectrum, LINES


def study():
    for waist, line in product((500, 5000, 50000), LINES):
        v, dv, f, _ = spectrum(line, 500000, waist, 32768)
        u = float(np.sin(np.radians(line[1])))

        def evaluate(values):
            return windows(wavelength_nm=line[0], dv=dv, amplitudes=values,
                           centers_nm=[0, 5000], widths_nm=[32000]*2)

        full = evaluate(f)
        for sigma in (4, 6, 8, 10):
            row = bound(wavelength_nm=line[0], waist_nm=waist, width_nm=32000,
                        u=u, sigma=sigma)
            truncated = evaluate(f[abs(v) <= row["limit"]])
            yield dict(wavelength_nm=line[0], waist_nm=waist, sigma=sigma,
                       difference=(truncated-full).tolist(), within=row["flux_error"] <= 1e-5,
                       **row)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
