"""Independent receiver integration on D510. #7 8238004354."""
import json
import numpy as np
from escape_rect import spectrum, channel, LINES, CASES
from os_photonics.chord_flux import integrate


def study():
    for line in LINES:
        u, v, _, _, f = spectrum(line, 500000, 768, 192)
        reference = channel(line, 500000, 768, 192)
        for (width, angle), expected in zip(CASES, reference):
            value = integrate(wavelength_nm=line[0], u=u, v=v, amplitudes=f,
                              center_nm=[265000,0], size_nm=[width,32000],
                              angle_rad=np.radians(angle), order=16, panel_nm=4000)
            yield dict(wavelength_nm=line[0], width_nm=width, angle_deg=angle,
                       flux=value, fft=expected, error=abs(value-expected),
                       within=bool(abs(value-expected)<=1e-8))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
