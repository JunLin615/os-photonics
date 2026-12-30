"""Separate a bounded homogeneous family from multi-line complex observations."""
from itertools import product
from math import pi, radians, sqrt
import numpy as np
from numpy.polynomial import Chebyshev, Legendre
from scipy.optimize import linprog
from radial_prediction import independent, GEOMETRY
from os_photonics import solve
from os_photonics.contrast_bound import sphere_absorption, bound


def harmonics(l):
    p = Legendre.basis(l)
    s = p.deriv()
    t = l*(l+1)*p-Legendre([0,1])*s
    return [f.convert(kind=Chebyshev).coef*(2*l+1)/(l*(l+1)) for f in (s,t)]


def enclosure(terms, tail, z, angle, component, half=.5, motion=.1, gain=.001):
    """Return nominal, six complex changes per unit box, and disk remainder."""
    value = 0j
    grad = np.zeros(6,complex)
    error = tail*(1+abs(z))
    for row in terms:
        l = row["l"]
        parity = (-1)**(l+1)
        polys = harmonics(l)
        for j,key in enumerate(("a","b")):
            field = row[key]
            v,r,n = (complex(*field[t]) for t in ("center","radius","index"))
            c = polys[j^component]*(1+(-1)**j*parity*z)
            m = np.arange(len(c))
            c *= np.sinc(m*radians(half)/pi)
            u = m*radians(angle)
            t = m*radians(motion)
            w = np.sum(c*np.cos(u))
            dw = -np.sum(c*t*np.sin(u))
            rem = np.sum(abs(c)*t*t)/2
            value += w*v
            grad[:3] += w*np.array([r,n/sqrt(2),1j*n/sqrt(2)])
            grad[5] += dw*v
            error += abs(w)*field["error"] + rem*abs(v)
            error += (abs(dw)+rem)*(abs(r)+abs(n)+field["error"])
    error += gain*(sum(abs(grad))+error)
    grad[3:5] = [gain*value,1j*gain*value]
    return value,grad,error


def separate(target, nominal, gradients, errors, phases=16):
    # Search real projections of complex readings. Recompute a bound
    # from the returned nonnegative weights, independent of LP feasibility.
    rotations = np.exp(2j*pi*np.arange(phases)/phases)
    y = ((target-nominal)[:,None]*rotations).real-errors[:,None]
    g = (gradients[:,None,:]*rotations[None,:,None]).real.reshape(-1,6)
    # Maximize y.w - ||G^T w||_1 over the probability simplex.
    A = np.block([[g.T,-np.eye(6)],[-g.T,-np.eye(6)]])
    sol = linprog(np.r_[-y.ravel(),np.ones(6)],A_ub=A,b_ub=np.zeros(12),
                  A_eq=np.r_[np.ones(y.size),np.zeros(6)][None,:],b_eq=[1.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    w = np.maximum(sol.x[:-6],0).reshape(y.shape)
    w /= w.sum()
    combined = w@rotations
    floor = (combined@(target-nominal)).real - abs((combined@gradients).real).sum()
    floor -= abs(combined)@errors
    return max(0.,floor/np.sum(abs(combined))),combined


def study(waves):
    data, forms = [], []
    for wave in waves:
        data.extend(independent(wave,np.zeros(6),.001)[:-1])
        case = dict(task="mie",radius_nm=142.08,n=[1.5,.01],wavelength_nm=wave,
                    force_irradiance_W_m2=1000,counter=dict(amplitude=[0,1]),max_order=12,
                    coefficient_range=dict(radius_error_nm=.02,index_radius=sqrt(2)*.0001))
        report = solve(case)["result"]["standing"]["coefficient_range"]
        if report["status"] != "bounded":
            raise ArithmeticError(report["status"])
        for z,angles in GEOMETRY:
            for angle in angles:
                for j in (0,1):
                    forms.append(enclosure(report["terms"],report["amplitude_tail"],z,angle,j))
        if len(waves)==1:
            # Independent field replay at every R,n,k,offset corner and
            # four gains on the unit disk. Check the complex remainder.
            center,grad,rem = map(np.asarray,zip(*forms))
            worst = 0.
            for r,n,k,t in product((-1.,1.),repeat=4):
                x = np.array([r,n,k,0.,0.,t])
                exact = independent(wave,x,0)[:-1]
                for g in (1,-1,1j,-1j):
                    x[3:5] = [g.real,g.imag]
                    residual = abs((1+.001*g)*exact-center-grad@x)
                    worst = max(worst,np.max(residual/rem))
            print(wave,"max corner fraction",worst)
            if not worst <= 1:
                raise ArithmeticError("escaped enclosure")
    nominal, gradients, errors = map(np.asarray,zip(*forms))
    floor,weights = separate(np.asarray(data),nominal,gradients,errors)
    print(waves,"error floor",floor,"max remainder",errors.max())
    if len(waves)==1 and floor>1e-4:
        reverse = sphere_absorption(coefficient_range=report,wavelength_nm=wave)
        direct = sphere_absorption(coefficient_range=report,wavelength_nm=wave,counter_modulus=1)
        change = bound(source="synthetic homogeneous family",wavelength_nm=wave,
                       direct_nm2=direct,reciprocal_nm2=reverse,gain_cap=1.001,
                       relative_contrast=0,required_change=float(floor-1e-4))
        print("whole-sphere absorption caps",direct,reverse,
              "necessary relative contrast",change["necessary_relative_contrast"])
    print("weights",[(i,complex(x)) for i,x in enumerate(weights) if x])


if __name__ == "__main__":
    study([532])
    study([488])
    study([532,488])
