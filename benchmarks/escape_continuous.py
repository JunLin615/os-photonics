"""Uniform window-position study with angular and spatial error. #7 8237068591."""
from functools import lru_cache
import json
from math import factorial
import numpy as np
from numpy.polynomial import Chebyshev
from flint import arb, ctx
from escape_gauss import gaussian, LINES
from escape_spatial import direct

R = 21000


def interpolate(line, v, f, n):
    wavelength, angle, *_ = line

    def evaluate(y):
        # Use short blocks to limit the complex exponential array.
        parts = []
        for block in np.array_split(y, n//16):
            phase = 2j*np.pi*block[:, None]*v/wavelength
            ex, ey, hx, hy = (np.exp(phase)@f).T
            parts.append((ex*hy.conj()-ey*hx.conj()).real)
        return np.concatenate(parts)

    density = Chebyshev.interpolate(evaluate, n-1, domain=[-R, R])
    integral = density.integ()
    # Supremum of |T'_j| on [-1,1] is j².
    curvature = 2*float(abs(density.coef)@np.arange(n)**2)/R
    h = (arb.pi()*angle/180).cos()
    scale = 2*arb.pi()*5000/wavelength
    c = 10/scale
    norm2 = (2*arb.pi()).sqrt()/scale*(h*scale/arb(2).sqrt()).erf()
    mass2 = (2*c)**2/(norm2*(h*h-c*c).sqrt()*wavelength)
    # Every product frequency is <= 2*10/5000 per nm.
    remainder = 2*mass2*(arb(R)*10/5000)**n/factorial(n)
    return integral, curvature, float(remainder.upper())


def search(models, width):
    rates = np.array([w*eta for w, _, _, _, eta in LINES])
    matrix = np.vstack((np.eye(3), rates*[-.92, .08, .08], [0, .5, .5]))
    curvature = abs(matrix)@np.array([q for _, q, _ in models])
    errors = np.array([width*err+1.47e-9+2e-13 for _, _, err in models])
    pad = abs(matrix)@errors

    @lru_cache(None)
    def margins(distance):
        c = np.array([-distance, distance])
        power = np.array([p(c+width/2)-p(c-width/2) for p, _, _ in models])
        return power.T@matrix.T-[0, 0, 0, 0, .70]

    def first(a, b):
        low = np.minimum(margins(a), margins(b))-curvature*(b-a)**2/8-pad
        if np.all(low >= 0):
            return None
        if b-a <= .5:
            return a, b
        mid = (a+b)/2
        return first(a, mid) or first(mid, b)

    bracket = first(0., 5000.)
    row = dict(width_nm=width, power_error=errors.tolist(),
               sampled=[margins(c)[1, :3].tolist() for c in (0, 5000)])
    if bracket is None:
        return dict(row, status="within", radius_nm=5000)
    a, b = bracket
    for upper in (b, min(5000., a+1)):
        trial = margins(upper)+pad
        if trial[:, -1].min() < 0:
            sign = (-1, 1)[int(trial[:, -1].argmin())]
            return dict(row, status="bracket", safe_nm=a, failed_nm=sign*upper,
                        signal_upper=float(.70+trial[:, -1].min()))
    return dict(row, status="unresolved", checked_to_nm=a)


def study():
    data = [gaussian(line, 2048) for line in LINES]
    references = {}
    for width in (28000, 30000, 32000):
        references[width] = np.array([[direct(line, width, center, v, f, 4, 48)
                                       for line, (v, _, f, _) in zip(LINES, data)]
                                      for center in (0, 5000)])
    for n in (128, 192):
        models = [interpolate(line, v, f, n) for line, (v, _, f, _) in zip(LINES, data)]
        for width, ref in references.items():
            row = search(models, width)
            gap = float(abs(ref-row["sampled"]).max())
            yield dict(nodes=n, **row, change=gap, agree=gap <= 1e-10)


if __name__ == "__main__":
    with ctx.workprec(96):
        for row in study():
            print(json.dumps(row, allow_nan=False), flush=True)
