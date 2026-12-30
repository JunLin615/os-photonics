"""Uniform D510, two-dimensional beam at the rear surface. #7 8237913031."""
from itertools import product
import json
import numpy as np
from escape_slit import LINES, metrics, fields, plate
from os_photonics.slit_flux import rectangles

CASES = list(product((100000, 160000), (0, 5, 15)))


def spectrum(line, depth, nx, ny, *, gauss=False):
    wl, angle, pol, _, _ = line
    u0, h = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    sigma = wl/(np.pi*5000)
    du, dv = 8*sigma/nx, 8*sigma/ny
    if gauss:
        nodes, weights = np.polynomial.legendre.leggauss(16)
        u = u0+du*(np.arange(nx)[:,None]+(nodes+1)/2-nx/2).reshape(-1,1)
        du = np.tile(weights*du/2,nx)[:,None]
    else:
        u = u0+du*(np.arange(nx)[:, None]+.5-nx/2)
    v = dv*(np.arange(ny)+.5-ny/2)
    r = np.hypot(u, v)
    w = np.sqrt(1-r*r)
    ex, ey, ez = (0, 1, 0) if pol == "s" else (h, 0, -u0)
    shift = (ex*u+ey*v+ez*w)/(1+u0*u+h*w)
    x, y, z = ex-(u0+u)*shift, ey-v*shift, ez-(h+w)*shift
    s, p = (u*y-v*x)/r, w*(u*x+v*y)/r-r*z
    assert np.max(abs(s*s+p*p-1)) < 1e-12
    envelope = np.exp(-((u-u0)**2+v*v)/sigma**2)
    if gauss:
        envelope /= np.sqrt(np.sum(envelope**2*du*dv))
    else:
        envelope /= np.linalg.norm(envelope)*np.sqrt(du*dv)
    s = s*envelope*plate(u, v, wl, depth, "s")
    p = p*envelope*plate(u, v, wl, depth, "p")
    f = np.array([fields(a, v, b, c) for a,b,c in zip(u[:,0], s, p)])*np.asarray(du*dv/wl)[...,None]
    return u[:,0], v, du, dv, f


def channel(line, depth, nx, ny):
    wl = line[0]
    _, _, du, dv, f = spectrum(line, depth, nx, ny)
    return rectangles(wavelength_nm=wl, du=du, dv=dv, amplitudes=f,
                      centers_nm=[[265000, 0]]*len(CASES), sizes_nm=[[x,32000] for x,_ in CASES],
                      angles_rad=np.radians([a for _,a in CASES]))


def study():
    for depth in (500000, 500381.30, 499731):
        coarse, fine = [np.array([channel(line, depth, n, n//4) for line in LINES]).T
                        for n in (384,768)]
        for (width, angle), a, b in zip(CASES, coarse, fine):
            left, right = metrics(a.tolist()), metrics(b.tolist())
            gap = max(abs(a-b).max().item(), abs(left["share"]-right["share"]),
                      abs(left["signal"]-right["signal"]))
            status = "unresolved" if gap > 1e-5 else "within" if (
                right["share"] <= .08 and right["signal"] >= .70) else "outside"
            yield dict(depth_nm=depth, width_nm=width, angle_deg=angle,
                       coarse=left, fine=right, gap=gap, status=status)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
