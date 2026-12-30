"""Numerical common sphere fit to calibrated complex S1 slit readings."""
from math import isfinite, pi


def predict(wavelength_nm, radius_nm, index, order, angles_deg, ratios, weights, *,
            channel="S1", normalize=True):
    """Uniform sphere in vacuum, +z lab x, one polarization at a time."""
    import numpy as np
    from scipy.special import spherical_jn as j, spherical_yn as y
    if (not all(isfinite(v) and v>0 for v in (wavelength_nm,radius_nm,index.real))
            or not isfinite(index.imag) or index.imag<0 or type(order) is not int or order<1):
        raise ValueError("require positive scales and passive index")
    if channel not in ("S1","S2") or type(normalize) is not bool:
        raise ValueError("choose S1 or S2 and boolean normalization")
    angles = np.asarray(angles_deg,float)
    z = np.asarray(ratios,complex)
    w = np.asarray(weights,complex)
    if (angles.ndim!=2 or not angles.size or z.shape!=(len(angles),)
            or w.shape not in ((angles.shape[1],),angles.shape) or
            (normalize and np.any(w.sum(axis=-1)==0)) or
            not all(np.isfinite(x).all() for x in (angles,z,w)) or
            angles.min()<0 or angles.max()>180):
        raise ValueError("require polar rows with finite slit weights")
    x = 2*pi*radius_nm/wavelength_nm
    m = np.arange(1,order+1)
    # Riccati logarithmic derivative, time factor exp(-i wt).
    t = index*x
    D = 1/t+j(m,t,True)/j(m,t)
    a,b = j(m,x),y(m,x)
    c,d = j(m,x,True),y(m,x,True)
    def coeff(u):
        v = (u-1/x)*a-c
        return v/(v+1j*((u-1/x)*b-d))
    electric,magnetic = coeff(D/index),coeff(D*index)
    mu = np.cos(np.deg2rad(angles))
    prev,p = np.zeros_like(mu),np.ones_like(mu)
    field = np.zeros_like(mu,dtype=complex)
    for l,A,B in zip(m,electric,magnetic):
        tau = l*mu*p-(l+1)*prev
        h = (-1)**(int(l)+1)*z[:,None]
        first,second = (p,tau) if channel=="S1" else (tau,p)
        field += (2*l+1)/(l*(l+1))*(A*(1+h)*first+B*(1-h)*second)
        prev,p = p,((2*l+1)*mu*p-(l+1)*prev)/l
    if normalize:
        w = w/w.sum(axis=-1,keepdims=True)
    result = field@w if w.ndim==1 else (field*w).sum(axis=-1)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite Mie field")
    return result


def search(*,study,ratios,observed,nodes,weights):
    """Propose a common candidate, leaving independent verification to the caller."""
    import numpy as np
    from scipy.optimize import minimize
    if any(r["channel"]!="S1" for r in study["readings"]):
        raise ValueError("S1 rows required")
    angles = np.array([r["angle_deg"] for r in study["readings"]])
    target = np.asarray(observed,complex)
    if target.shape!=angles.shape or not np.isfinite(target).all():
        raise ValueError("one finite normalized reading per angle required")
    nodes = np.asarray(nodes,float)
    if nodes.ndim!=1 or not np.isfinite(nodes).all() or np.any(abs(nodes)>1):
        raise ValueError("expected slit coordinates in [-1,1]")
    if any(not isfinite(study[k]) or study[k]<0 for k in (
            "slit_half_deg","radius_error_nm","index_radius","gain_error","offset_limit_deg")):
        raise ValueError("require finite nonnegative error limits and aperture")
    base = angles[:,None]+study["slit_half_deg"]*nodes
    def unpack(v):
        return dict(radius_nm=study["radius_nm"]+v[0]*study["radius_error_nm"],
                    index=complex(*study["n"])+complex(*v[1:3])*study["index_radius"],
                    gain=1+complex(*v[3:5])*study["gain_error"],
                    offset_deg=v[5]*study["offset_limit_deg"])
    def error(v):
        a = unpack(v)
        y = predict(study["wavelength_nm"],a["radius_nm"],a["index"],study["max_order"],
                    base+a["offset_deg"],ratios,weights)
        return abs(target-a["gain"]*y)
    # Use an epigraph in units of the specified tolerance.
    scale = study["error"]
    if not isfinite(scale) or scale<=0:
        raise ValueError("require positive tolerance")
    def slack(v):
        return np.r_[1-v[1:3]@v[1:3],1-v[3:5]@v[3:5],v[6]-error(v)/scale]
    start = np.zeros(7)
    start[6] = error(start).max()/scale
    result = minimize(lambda v:v[6],start,method="SLSQP",bounds=[(-1,1)]*6+[(0,None)],
                      constraints=[dict(type="ineq",fun=slack)],options=dict(maxiter=160,ftol=1e-9))
    v = result.x.copy()
    for i in (1,3):
        pair = v[i:i+2]
        pair /= max(1.,np.linalg.norm(pair))
    v[:6] *= 1-1e-9
    return dict(candidate=unpack(v),residual=error(v).tolist(),converged=bool(result.success))
