"""Check signed rotated flux by spatial field quadrature."""
import numpy as np
from os_photonics.slit_flux import rectangles, fields, windows

rng = np.random.default_rng(1584)
u, v = np.arange(4)*.06-.1, np.arange(5)*.05-.15
s, p = rng.normal(size=(2,4,5))+1j*rng.normal(size=(2,4,5))
f = np.array([fields(a,v,b,c) for a,b,c in zip(u,s,p)])
args = dict(wavelength_nm=620, du=.06, dv=.05, amplitudes=f)
center, size = [113.,-155.], [551.,382.]
angles = [0., .45, -1.9, np.pi/2]
got = rectangles(**args, centers_nm=[center]*4, sizes_nm=[size]*4, angles_rad=angles)
nodes, weights = np.polynomial.legendre.leggauss(14)
for angle, value in zip(angles, got):
    c, t = np.cos(angle), np.sin(angle)
    total = 0.
    for i,x in enumerate(nodes*size[0]/2):
        for j,y in enumerate(nodes*size[1]/2):
            X,Y = center[0]+c*x-t*y, center[1]+t*x+c*y
            phase = np.exp(2j*np.pi/620*(u[:,None]*X+v*Y))
            a,b,h,k = np.einsum("ij,ijk->k",phase,f)
            total += weights[i]*weights[j]*(a*k.conjugate()-b*h.conjugate()).real
    assert np.isclose(total*np.prod(size)/4,value,rtol=1e-12)
period = [620/.06,620/.05]
full = rectangles(**args, centers_nm=[center], sizes_nm=[period], angles_rad=[0])[0]
assert np.isclose(full, np.prod(period)*np.sum(abs(s)**2+abs(p)**2),rtol=1e-12)
strip = rectangles(**dict(args, amplitudes=f[:1]), centers_nm=[center],
                   sizes_nm=[size], angles_rad=[0])[0]
one = windows(wavelength_nm=620,dv=.05,amplitudes=f[0],centers_nm=[center[1]],widths_nm=[size[1]])
assert np.isclose(strip, size[0]*one[0],rtol=1e-12)
