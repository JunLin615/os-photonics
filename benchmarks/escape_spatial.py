"""Spatial quadrature remainder after angular quadrature. #7 8236976173."""
from itertools import product
from math import factorial
import json
from flint import arb, ctx
from escape_gauss import LINES, gaussian, integrate


def remainder(line, width, segments, order):
    wavelength, angle, *_ = line
    h = (arb.pi()*angle/180).cos()
    scale = 2*arb.pi()*5000/wavelength
    cutoff = 10/scale
    wmin = (h*h-cutoff*cutoff).sqrt()
    norm2 = (2*arb.pi()).sqrt()/scale*(scale*h/arb(2).sqrt()).erf()
    # Sum of either field's vector coefficient norms squared after
    # summation, using positive angular weights and passive transmission.
    mass2 = (2*cutoff)**2/(norm2*wmin*wavelength)
    # Maximum phase change from the subinterval center in any product.
    phase = arb(10)*width/(5000*segments)
    err = 2*width*mass2*phase**(2*order)/factorial(2*order)
    if not err.is_finite():
        raise ArithmeticError("unresolved spatial remainder")
    return err.upper()


def direct(line, width, center, v, f, segments, order):
    length = width/segments
    return sum(integrate(wavelength_nm=line[0], v=v, amplitudes=f,
                         center_nm=center+(j+.5-segments/2)*length,
                         width_nm=length, order=order) for j in range(segments))


def study():
    for line in LINES:
        v, _, f, _ = gaussian(line, 2048)
        for width in (28000, 30000, 32000):
            bounds = []
            for segments, order in product((1, 2, 4), (32, 48, 64)):
                spatial = remainder(line, width, segments, order)
                total = spatial+arb("2e-13")+arb("1.47e-9")
                bounds.append(dict(segments=segments, order=order, spatial=str(spatial),
                                   within=bool(total < arb("1e-5"))))
            for center in (0, 5000):
                value = direct(line, width, center, v, f, 4, 48)
                single = direct(line, width, center, v, f, 1, 64)
                yield dict(wavelength_nm=line[0], width_nm=width, center_nm=center,
                           power=value, difference=value-single, bounds=bounds)


if __name__ == "__main__":
    with ctx.workprec(96):
        for row in study():
            print(json.dumps(row, allow_nan=False), flush=True)
