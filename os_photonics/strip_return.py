"""Rigid coherent beam on a finite lossless plate with a linear coating map."""
from cmath import exp as phase
from math import cos, erf, exp, isfinite, pi, radians, sin, sqrt

from . import solve


def propagate(*, source, layers, substrate_n, thickness_nm, wavelength_nm,
              angle_deg, polarization, edge_nm, center_nm, waist_nm,
              slope_per_mm=0., panels=2, run=solve):
    """Fractions of an uncut one-dimensional Gaussian in air, positive x travel."""
    a,b = edge_nm
    n,d,w = substrate_n,thickness_nm,waist_nm
    if (not isinstance(source,str) or not source.strip() or
            not all(type(t) in (int,float) and isfinite(t)
                    for t in (a,b,n,d,w,wavelength_nm,angle_deg,center_nm,slope_per_mm)) or
            not (a<b and n>1 and d>0 and w>0 and wavelength_nm>0 and 0<angle_deg<90)
            or polarization not in ("s","p") or type(panels)!=int or not 1<=panels<=128
            or not min(1+x*1e-6*slope_per_mm for x in (a,b))>0):
        raise ValueError("expected a transparent air/glass strip and positive angle")
    kx = sin(radians(angle_deg))
    q = sqrt(n*n-kx*kx)
    step = d*kx/q
    if not step>0 or (b-a)/step>2000:
        raise ValueError("unresolved path count")
    y = q if polarization=="s" else n*n/q
    air = cos(radians(angle_deg))
    if polarization=="p":
        air = 1/air
    rear = (y-air)/(y+air)
    hop = phase(2j*pi*d*q/wavelength_nm)
    # Integrate over one round-trip displacement. Split whenever the
    # last front or back encounter changes. Every x belongs to one chain.
    period = 2*step
    length = b-a
    offsets = {0.,min(period,length),length%period,(length-step)%period}
    cuts = sorted(v for v in offsets if v<=length)
    chains,requests = [],[]
    for left,right in zip(cuts,cuts[1:]):
        half = (right-left)/(2*panels)
        for panel in range(panels):
            for root,weight in ((.1834346424956498,.362683783378362),
                                (.525532409916329,.3137066458778873),
                                (.7966664774136267,.2223810344533745),
                                (.9602898564975363,.1012285362903763)):
                for sign in (-1,1):
                    u = left+(2*panel+1+sign*root)*half
                    points = []
                    while u<length:
                        if len(requests)>=4096 or (len(requests)+1)*(1+len(layers))>65536:
                            raise ValueError("reduce strip quadrature or layer count")
                        x = a+u
                        points.append((x,u+step<length))
                        factor = 1+x*1e-6*slope_per_mm
                        local = [dict(r,thickness_nm=r["thickness_nm"]*factor) for r in layers]
                        requests.append(dict(task="film",layers=local,substrate_n=n,
                                             angle_deg=angle_deg,wavelength_nm=wavelength_nm,
                                             polarization=polarization))
                        u += period
                    chains.append((half*weight,points))
    values = iter(run(requests))
    incident = reflected = transmitted = spill = 0.
    for weight,points in chains:
        inward = 0j
        for x,back_hit in points:
            f = next(values)["result"]
            if any(k!=0 for _,k in f["indices"]) or f["T"]<1e-16:
                raise ValueError("require lossless coating with resolved transmission")
            r,t = complex(*f["r"]),complex(*f["t"])
            t = t/abs(t)*sqrt(f["T"])
            reverse = -r.conjugate()*t/t.conjugate()
            g = (2/pi)**.25/sqrt(w)*exp(-((x-center_nm)/w)**2)
            incident += weight*g*g
            reflected += weight*abs(r*g+t*inward)**2
            forward = t*g+reverse*inward
            if not back_hit:
                inward = forward
                break
            transmitted += weight*(1-rear**2)*abs(forward)**2
            inward = forward*rear*hop**2
        spill += weight*abs(inward)**2
    exact = (erf(sqrt(2)*(b-center_nm)/w)-erf(sqrt(2)*(a-center_nm)/w))/2
    return dict(source=source,step_nm=step,samples=len(requests),R=reflected,T=transmitted,
                side=spill,missed=1-exact,quadrature_error=incident-exact,
                balance_error=incident-reflected-transmitted-spill)


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(propagate(**json.load(sys.stdin)),allow_nan=False))
