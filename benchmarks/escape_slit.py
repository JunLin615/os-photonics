"""D510 infinite x, coherent rear slit. #7 8236712223."""
import json
import numpy as np
from strip_y import LINES
from escape_transverse import metrics
from os_photonics.slit_flux import fields, integrate


def plate(u, v, wavelength, depth, pol):
    k = 2*np.pi/wavelength
    delta = (550-wavelength)*(.0001 if wavelength < 550 else .02/350)

    def port(n):
        z = np.sqrt(n*n-u*u-v*v)
        return z, z if pol == "s" else n*n/z

    _, air = port(1)
    y = air
    t, reverse = 1., 0.
    layers = [(n+delta, 510/4/np.sqrt(n*n-.5)) for n in (2.15, 1.45)*8]
    for n, d in layers+[(1.52, depth), (1., 0.)]:
        z, dest = port(n)
        r = (y-dest)/(y+dest)
        delay = np.exp(1j*k*z*d)
        t = t*np.sqrt(1-r*r)*delay/(1-r*reverse)
        reverse = (reverse-r)*delay**2/(1-r*reverse)
        y = dest
    assert np.max(abs(abs(t)**2+abs(reverse)**2-1)) < 1e-10
    return t


def spectrum(line, depth, waist, count):
    wavelength, angle, pol, _, _ = line
    u, h = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    # Midpoints in v=ky/k0. Include the whole propagating interval.
    dv = 2*h/count
    v = -h+(np.arange(count)+.5)*dv
    return angular_samples(line, depth, waist, v, dv)


def angular_samples(line, depth, waist, v, dv, norm=None):
    wavelength, angle, pol, _, _ = line
    u, h = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    w = np.sqrt(1-u*u-v*v)
    r = np.hypot(u, v)
    # Parallel transport the input from (u,0,h) along the shorter arc.
    e = np.array([0., 1., 0.] if pol == "s" else [h, 0., -u])
    factor = (e[0]*u+e[1]*v+e[2]*w)/(1+u*u+h*w)
    x, y, z = e[0]-2*u*factor, e[1]-v*factor, e[2]-(h+w)*factor
    s, p = (-x*v+y*u)/r, (x*u+y*v)*w/r-z*r
    assert np.max(abs(s*s+p*p-1)) < 1e-12
    envelope = np.exp(-(np.pi*waist*v/wavelength)**2)
    envelope /= np.sqrt(dv*(envelope@envelope)) if norm is None else norm
    s = envelope*s*plate(u, v, wavelength, depth, "s")
    p = envelope*p*plate(u, v, wavelength, depth, "p")
    if norm is None:
        total = float(dv*(np.vdot(s, s)+np.vdot(p, p)).real)
    else:
        total = float(dv@(abs(s)**2+abs(p)**2))
    f = fields(u, v, s, p)*np.asarray(dv)[..., None]/np.sqrt(wavelength)
    return v, dv, f, total


def channel(line, depth, waist, count, order):
    wavelength = line[0]
    v, _, f, total = spectrum(line, depth, waist, count)
    slit = integrate(wavelength_nm=wavelength, v=v, amplitudes=f,
                     center_nm=0, width_nm=2000, order=order)
    return slit, total


def study():
    for depth in (500000, 500381.30, 499731):
        for waist in (500, 5000, 50000):
            runs = [np.array([channel(line, depth, waist, n, m) for line in LINES])
                    for n, m in ((16384, 16), (32768, 32))]
            gap = float(abs(runs[1]-runs[0]).max())
            slit, full = [metrics(t.tolist()) for t in runs[1].T]
            yield dict(depth_nm=depth, waist_nm=waist, slit=slit, full=full, gap=gap,
                       status="unresolved" if gap > 1e-5 else "within" if
                       slit["share"] <= .08 and slit["signal"] >= .70 else "outside")


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
