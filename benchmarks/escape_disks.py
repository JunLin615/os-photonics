"""Analytic Gauss remainder for D510 angular integration. #7 8236925626."""
import json
from flint import acb, arb, ctx
from strip_y import LINES


def root(z):
    if not z.real > 0:
        raise ArithmeticError("square root branch")
    return z.sqrt()


def transmission(v, u, w, wavelength, pol, method):
    k = 2*arb.pi()/wavelength
    delta = arb(550-wavelength)/(10000 if wavelength < 550 else 17500)
    layers = []
    for n in (arb("2.15"), arb("1.45")):
        d = arb(510)/4/(n*n-arb(".5")).sqrt()
        layers.append((n+delta, d))
    y = w if pol == "s" else 1/w
    t, reverse, common = acb(1), acb(0), acb(1)
    for n, d in layers*8+[(arb("1.52"), 500000), (arb(1), 0)]:
        z = root(n*n-u*u-v*v)
        dest = z if pol == "s" else n*n/z
        r = (y-dest)/(y+dest)
        delay = (acb(0, 1)*k*z*d).exp()
        if method == "glass" and d == 500000:
            # Factor the glass delay before bounding the rear interface.
            air = w if pol == "s" else 1/w
            rear = (dest-air)/(dest+air)
            magnitude = (-k*z.imag*d).exp()
            lower = abs(common-r*reverse)-abs(rear*(reverse-r*common))*magnitude**2
            if not lower > 0:
                raise ArithmeticError("unresolved glass denominator")
            return abs(t*root(1-r*r)*root(1-rear*rear))*magnitude/lower
        if method != "recursive":
            t *= root(1-r*r)*delay
            reverse, common = (reverse-r*common)*delay**2, common-r*reverse
            y = dest
            continue
        denominator = 1-r*reverse
        if not abs(denominator) > 0:
            raise ArithmeticError("unresolved denominator")
        t *= root(1-r*r)*delay/denominator
        reverse = (reverse-r)*delay**2/denominator
        y = dest
    if not abs(common) > 0:
        raise ArithmeticError("unresolved common denominator")
    return t/common


def estimate(line, panels, method):
    wavelength, angle, pol, _, _ = line
    theta = arb.pi()*angle/180
    u, h = theta.sin(), theta.cos()
    k = 2*arb.pi()/wavelength
    scale = k*5000
    limit = 10/scale
    assert limit < h
    norm = ((2*arb.pi()).sqrt()/scale*(h*scale/arb(2).sqrt()).erf()).sqrt()
    half = limit/panels
    rad = 3*half
    total = arb(0)
    # Both signs covered by symmetry of the disk magnitude bounds.
    for j in range(panels//2):
        v = acb((2*j+1)*half+arb(0, rad.upper()), arb(0, rad.upper()))
        w, r = root(h*h-v*v), root(u*u+v*v)
        e = (0, 1, 0) if pol == "s" else (h, 0, -u)
        factor = (e[0]*u+e[1]*v+e[2]*w)/(1+u*u+h*w)
        x, y, z = e[0]-2*u*factor, e[1]-v*factor, e[2]-(h+w)*factor
        s = (-x*v+y*u)/r*transmission(v, u, w, wavelength, "s", method)
        p = ((x*u+y*v)*w/r-z*r)*transmission(v, u, w, wavelength, "p", method)
        # Tangential s and p vector norms, for both E and H.
        direction = (u*u+abs(v)**2).sqrt()/abs(r)
        amplitude = direction*(abs(s)+abs(p))*(1+abs(w))/abs(root(w))
        envelope = (-(scale*v)**2/4).exp()
        bound = amplitude*abs(envelope)*(k*rad*21000).exp()/norm
        if not bound.is_finite():
            raise ArithmeticError("nonfinite field")
        total += 4*half*bound.upper()
    # Taylor through degree 31 on each disk. Positive Gauss weights
    # integrate constants, hence the factor two for the two remainders.
    error = 2*total/(arb(3)**32)/(1-arb(1)/3)
    flux = arb(32000)/wavelength*error*(2*arb.pi().sqrt()+error)
    return dict(field_scaled=str(error.upper()), flux_upper=str(flux.upper()),
                within=bool(flux.upper()+arb("1.47e-9") <= arb("1e-5")))


if __name__ == "__main__":
    with ctx.workprec(96):
        for line in LINES:
            for n in (1024, 2048, 4096):
                for method in ("recursive", "common", "glass"):
                    try:
                        row = estimate(line, n, method)
                    except ArithmeticError as exc:
                        row = dict(unresolved=str(exc))
                    print(json.dumps(dict(wavelength_nm=line[0], panels=n, method=method, **row)), flush=True)
