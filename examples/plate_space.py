"""Spatial quadrature plus shared coherent depth. #7 8235986213."""
import json
from math import erf
import numpy as np
from robust_dichroic import receiver_case
from os_photonics.common_plate import gaussian_strip, response, scan


def prepare(panels, order, assignment=(1,.5,0)):
    spec = receiver_case(510, panels)
    d = np.array([r["thickness_nm"] for r in spec["layers"]])
    for ray, eta, left in zip(spec["samples"], (.8,.4,.2), assignment):
        w = ray["wavelength_nm"]
        n = [np.interp(w,*np.array(layer["n"]["samples"]).T[:2]) for layer in spec["layers"]]
        yield gaussian_strip(wavelength_nm=w, angle_deg=ray["angle_deg"],
                             polarization=ray["polarization"], substrate_n=spec["substrate_n"],
                             indices=n, nominal_nm=d, slope_nm_mm=.01*d, x_mm=[-1,1],
                             centers_mm=[-.7,.7], radius_mm=.3, panels=panels, order=order,
                             weights=np.array([left,1-left])*w*eta*erf(2*np.sqrt(2)))


def study():
    depths = np.arange(500000,500101,10)
    control = np.array([response(line,depths)[0] for line in prepare(128,16)])
    for n in (64,256,1024):
        lines = list(prepare(n,8))
        delta = abs(np.array([response(line,depths)[0] for line in lines])-control)
        box = scan(target=lines[0], others=lines[1:], thickness_nm=[500000,500100],
                   panels=2048, ceiling=.08)
        output = dict(panels=n, status=box["status"], residual=delta.tolist(),
                      spatial_error=[line["spatial_error"] for line in lines])
        if box["status"] == "bounded":
            width = np.diff(box["depths_nm"])
            output.update(minimum=box["minimum"], maximum=box["maximum"],
                          within_nm=width[box["within"]].sum(), above_nm=width[box["above"]].sum(),
                          unresolved_nm=width[~(box["above"]|box["within"])].sum())
        yield output


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
