"""Gauss versus midpoint angular integration. #7 8236925626."""
from itertools import product
import json
from math import erf
import numpy as np
from escape_slit import LINES, spectrum, angular_samples
from os_photonics.slit_flux import windows, integrate


def gaussian(line, panels):
    wavelength, angle, *_ = line
    scale = 2*np.pi*5000/wavelength
    h = np.cos(np.radians(angle))
    norm = np.sqrt(np.sqrt(2*np.pi)/scale*erf(h*scale/np.sqrt(2)))
    x, weights = np.polynomial.legendre.leggauss(16)
    half = 10/scale/panels
    v = (half*(2*np.arange(panels)[:, None]+1-panels+x)).ravel()
    return angular_samples(line, 500000, 5000, v, np.tile(weights*half, panels), norm)


def study():
    centers, widths = zip(*product((0, 5000), (28000, 30000, 32000)))
    for line in LINES:
        wavelength = line[0]
        _, dv, f, _ = spectrum(line, 500000, 5000, 32768)
        reference = windows(wavelength_nm=wavelength, dv=dv, amplitudes=f,
                            centers_nm=centers, widths_nm=widths)
        for panels in (1024, 2048, 4096):
            v, _, values, _ = gaussian(line, panels)
            for center, width, ref in zip(centers, widths, reference):
                value = integrate(wavelength_nm=wavelength, v=v, amplitudes=values,
                                  center_nm=center, width_nm=width, order=64)
                yield dict(wavelength_nm=wavelength, panels=panels, center_nm=center,
                           width_nm=width, power=value, midpoint=float(ref),
                           agree=bool(abs(ref-value) <= 1e-5))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
