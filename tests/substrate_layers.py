"""Independent characteristic matrices and spectral work for a finite line scatterer."""
import numpy as np
from os_photonics import solve

layers = [dict(thickness_nm=70, n=[1.6,.1]), dict(thickness_nm=130, n=[1.3,.03])]
case = dict(task="substrate2d", wavelength_nm=532, pitch_nm=20, angle_deg=25,
            gap_nm=30, indices=[[[1.45,.02]]], layers=layers, panels=12)
k = 2*np.pi/532
depth = k*40


def coefficients(q, m, tm, w):
    # Propagate both tangential components backwards from a unit outgoing wave.
    v = w if m == 1 else np.sqrt(m*m-q*q+0j)
    E = np.ones_like(w)
    H = v/m**2 if tm else v
    for layer in layers[::-1]:
        eps = complex(*layer["n"])**2
        z = np.sqrt(eps-q*q)
        y = z/eps if tm else z
        d = k*z*layer["thickness_nm"]
        E, H = np.cos(d)*E-1j*np.sin(d)*H/y, np.cos(d)*H-1j*np.sin(d)*y*E
    return (w*E-H)/(w*E+H), 2*w/(w*E+H)


for m in (1, 1.5):
    for pol in ("TE","TM"):
        tm = pol == "TM"
        out = solve(dict(case, substrate_n=m, polarization=pol))["result"]
        assert out["status"] == "computed" and abs(out["balance_error_nm"]) < 1e-12
        assert abs(out["excess_balance_nm"]) < 1e-12
        np.testing.assert_allclose(out["layer_excess_absorption_nm"],
                                   np.array(out["layer_scattered_absorption_nm"])+out["interference_nm"]["layer"])
        ref = solve(dict(task="film", wavelength_nm=532, substrate_n=m, layers=layers,
                         angle_deg=25, polarization="p" if tm else "s"))["result"]
        np.testing.assert_allclose(out["specular"]["layer_absorption"], [a["A"] for a in ref["fields"]])
        np.testing.assert_allclose(out["specular"]["T"], ref["T"])
        np.testing.assert_allclose(out["reflection"], np.array(ref["r"])*(-1 if tm else 1))
        # Gauss over three separate angle/decay intervals with a shorter tail.
        a, b = np.polynomial.legendre.leggauss(512)
        t, dt = (a+1)*np.pi/4, b*np.pi/4
        groups = [(np.sin(t),dt,np.cos(t)+0j)]
        U = np.sqrt(m*m-1)
        if U:
            groups.append((np.hypot(1,U*np.sin(t)),dt*U*np.cos(t)/np.hypot(1,U*np.sin(t)),1j*U*np.sin(t)))
        u = U+32*(t/(np.pi/2))**2/(2*depth)
        groups.append((np.hypot(1,u),dt*64*t/(np.pi/2)**2/(2*depth)/np.hypot(1,u),1j*u))
        image, heat, tail = 0j, 0., 0.
        strength = (20*k)**4*abs((1.45+.02j)**2-1)**2
        x = abs(complex(*out["Ex" if tm else "Ey"][0][0]))**2
        z = abs(complex(*out["Ez"][0][0]))**2 if tm else 0
        for q, weight, w in groups:
            r, trans = coefficients(q,m,tm,w)
            v = w if m == 1 else np.sqrt(m*m-q*q+0j)
            radiation = v.real*abs(trans)**2/(abs(w)*(m*m if tm else 1))
            work = np.where(q<1,1-abs(r)**2,2*r.imag)-radiation
            power = abs(w)**2*x+q*q*z if tm else x
            loss = strength*power*np.exp(-2*w.imag*depth)*work*weight/(4*np.pi*k)
            heat += loss.sum()
            tail += loss[q>m].sum()
            image += np.sum(weight*np.where(q<1,1j,1)*np.exp(2j*w*depth)*r*
                            (-w*w if tm else 1))/(2*np.pi)
        assert tail > 1e-6
        delta = abs(image-complex(*out["self_reflected"][0]))
        print(m, pol, out["coating_nm"], tail, abs(heat-out["coating_nm"]), delta)
        assert delta < 1e-8 and abs(heat-out["coating_nm"]) < 1e-9
