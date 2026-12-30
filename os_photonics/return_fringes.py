"""Interpolate demodulated path correlations, preserving fast optical phase."""
import numpy as np
from numpy.polynomial import chebyshev as ch


def prepare(*, correlations, thickness_nm, rate_rad_nm, nodes):
    """correlations(h) returns the real DC term and doubled complex harmonics."""
    a,b = thickness_nm
    if (not 0 < a < b < np.inf or not 0 < rate_rad_nm < np.inf
            or type(nodes) is not int or nodes < 2):
        raise ValueError("invalid thickness range, phase rate or node count")
    x = ch.chebpts1(nodes)
    depths = a+(x+1)*(b-a)/2
    data = np.array([correlations(float(t)) for t in depths],complex)
    if (data.ndim != 2 or not data.shape[1] or not np.isfinite(data).all()
            or not np.all(np.diff(depths) > 0)):
        raise ValueError("need finite matching correlations at distinct nodes")
    coeff = ch.chebfit(x,data,nodes-1)
    return dict(thickness_nm=(a,b), rate_rad_nm=rate_rad_nm, coefficients=coeff)


def evaluate(model, depths_nm):
    a,b = model["thickness_nm"]
    h = np.asarray(depths_nm,float)
    if h.ndim != 1 or not np.all((h >= a) & (h <= b)):
        raise ValueError("requested depth outside interpolation interval")
    phase = np.exp(1j*model["rate_rad_nm"]*h)
    values = ch.chebval(2*(h-a)/(b-a)-1,model["coefficients"])
    out = np.zeros_like(phase)
    for row in values[::-1]:
        out = out*phase+row
    if not np.isfinite(out).all():
        raise ArithmeticError("unresolved optical phase")
    return out.real


def curvature(model):
    """Uniform absolute second derivative of the fitted response per nm²."""
    a,b = model["thickness_nm"]
    c = model["coefficients"]
    d = ch.chebder(c,scl=2/(b-a),axis=0)
    dd = ch.chebder(d,scl=2/(b-a),axis=0)
    freq = model["rate_rad_nm"]*np.arange(c.shape[1])
    return float((abs(dd).sum(0)+2*freq*abs(d).sum(0)+freq**2*abs(c).sum(0)).sum())


def path_error(*, angle_deg, polarization, wavelength_nm, indices, substrate_n, slope_nm_mm,
               width_mm, waist_mm, thickness_nm, panels, nodes, disk_nm):
    """Rigid coherent rear transmission. Eight Gauss nodes per spatial panel.

    Equal-index exterior air, lossless propagating layers. Positive x travel,
    thickness-independent spot centers, one strip and no side returns.
    """
    from math import comb
    a,b = thickness_nm
    if (not 0 < a < b < np.inf or not 0 < angle_deg < 90 or polarization not in ("s","p")
            or not all(0 < v < np.inf for v in (width_mm,waist_mm,wavelength_nm,disk_nm))
            or type(panels) is not int or panels < 1 or type(nodes) is not int or nodes < 2
            or np.shape(slope_nm_mm) != (len(indices),)):
        raise ValueError("invalid strip, layer slopes or resolution")
    u = np.sin(np.deg2rad(angle_deg))
    n = np.r_[1.,indices,substrate_n]
    if not np.all((n > u) & (n < np.inf)):
        raise ValueError("nonpropagating medium")
    q = np.sqrt(n*n-u*u)
    y = q if polarization == "s" else n*n/q
    norm = np.exp(abs(np.diff(np.log(y))).sum()/2)
    speed = 2*np.pi/wavelength_nm*(q[1:-1]@np.abs(slope_nm_mm))
    radius = min(waist_mm,np.log1p(.5/norm)/speed) if speed else waist_mm
    hop = 1e-6*u/q[-1]
    count = int(np.ceil((width_mm/(hop*a)-1)/2))
    if count <= 0 or (2*count-1)*hop*b >= width_mm or (2*count+1)*hop*a <= width_mm:
        raise ValueError("split at changes of path count")
    # Each moving rear cut and each path displacement has slope between
    # zero and (2*count-1)*hop. The same bound holds for their difference.
    shift = (2*count-1)*hop*disk_nm
    if not 0 < shift <= radius:
        raise ValueError("reduce thickness disk to fit analytic coating domain")
    rear = abs((y[-1]-y[0])/(y[-1]+y[0]))
    # Coating t and reverse r are bounded by 2 and 3 on the disk.
    peak = np.sqrt(2/np.pi)/waist_mm
    bound = peak*(2*sum((3*rear)**j for j in range(count)))**2
    longest = max(2*hop*b if count > 1 else 0.,width_mm-(2*count-1)*hop*a)
    gauss = (width_mm*bound*np.exp(2*(radius/waist_mm)**2)
             *(longest/(panels*radius))**16/(17*comb(16,8)**2))
    # Freeze phase at the evaluation depth. The real projection of
    # the finite quadrature sum interpolates at the same Chebyshev roots.
    length = width_mm+count*shift
    interp = 2*length*bound*np.exp(2*(shift/waist_mm)**2)*((b-a)/(4*disk_nm))**nodes
    if not all(0 < v < np.inf for v in (gauss,interp)):
        raise ArithmeticError("unresolved approximation error")
    return dict(gauss=gauss,interpolation=interp,count=count,radius_mm=radius)
