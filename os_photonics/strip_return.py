"""Rigid coherent beam on a finite lossless plate with a linear coating map."""
from cmath import exp as phase
from math import cos, erf, exp, isfinite, pi, radians, sin, sqrt

from . import solve


def _paired_response(chains,values,incident,rear,hop,weight,gamma,radius,overlap):
    # Each port stores the incoherent contribution and a complex coefficient.
    # Gamma multiplies conjugate(left)*right in the integrated intensity.
    blend = 2*sqrt(weight*(1-weight))
    ports = {name:[0.,0j] for name in ("R","T","side","intercepted")}

    def accumulate(name,dx,x,y):
        ports[name][0] += dx*((1-weight)*abs(x)**2+weight*abs(y)**2)
        ports[name][1] += dx*blend*x.conjugate()*y

    for dx,points in chains:
        inward = (0j,0j)
        for position,back_hit in points:
            r,t,reverse = next(values)
            pair = incident(position)
            accumulate("intercepted",dx,*pair)
            accumulate("R",dx,*(r*g+t*z for g,z in zip(pair,inward)))
            inward = tuple(t*g+reverse*z for g,z in zip(pair,inward))
            if not back_hit:
                break
            accumulate("T",dx*(1-rear**2),*inward)
            inward = tuple(z*rear*hop**2 for z in inward)
        accumulate("side",dx,*inward)

    beta = blend*overlap
    denominator = 1+beta*gamma.real
    if min(denominator,1-beta*radius)<1e-8:
        raise ValueError("possible cancellation of incident field")
    def summarize(a,z):
        # Write the power as a+Re(gamma*(z-a*beta))/(1+beta Re(gamma)).
        # Extremal level lines are tangent to the coherence disk.
        h = z-a*beta
        k = 1-(radius*beta)**2
        center = a-radius**2*beta*h.real/k
        span = radius*sqrt(h.real**2+k*h.imag**2)/k
        return dict(value=(a+(gamma*z).real)/denominator,
                    range=[center-span,center+span],diagonal=a,cross=[z.real,z.imag])
    return {name:summarize(*v) for name,v in ports.items()},beta


def propagate(*, source, layers, substrate_n, thickness_nm, wavelength_nm,
              angle_deg, polarization, edge_nm, center_nm, waist_nm,
              slope_per_mm=0., panels=2, partner=None, run=solve):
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
    def scattering():
        for row in run(requests):
            f = row["result"]
            if any(k!=0 for _,k in f["indices"]) or f["T"]<1e-16:
                raise ValueError("require lossless coating with resolved transmission")
            r,t = complex(*f["r"]),complex(*f["t"])
            t = t/abs(t)*sqrt(f["T"])
            yield r,t,-r.conjugate()*t/t.conjugate()

    other,weight,gamma,radius = center_nm,0.,0j,0.
    if partner is not None:
        other,weight,radius = (partner[k] for k in ("center_nm","weight","radius"))
        real,imag = partner["gamma"]
        if not all(type(v) in (int,float) and isfinite(v) for v in (other,weight,radius,real,imag)):
            raise ValueError("finite partner parameters required")
        gamma = complex(real,imag)
        if not 0<=weight<=1 or not abs(gamma)<=radius<=1:
            raise ValueError("invalid weight or degree of coherence")
    def incident(x):
        return tuple((2/pi)**.25/sqrt(w)*exp(-((x-c)/w)**2) for c in (center_nm,other))
    overlap = exp(-.5*((center_nm-other)/w)**2)
    ports,beta = _paired_response(chains,scattering(),incident,rear,hop,weight,gamma,radius,overlap)
    def fraction(c):
        return (erf(sqrt(2)*(b-c)/w)-erf(sqrt(2)*(a-c)/w))/2
    exact = ((1-weight)*fraction(center_nm)+weight*fraction(other)+
             beta*gamma.real*fraction((center_nm+other)/2))/(1+beta*gamma.real)
    power = {k:v["value"] for k,v in ports.items()}
    intercepted = power.pop("intercepted")
    extra = {} if partner is None else dict(partner=partner,ports=ports,beta=beta)
    return dict(source=source,step_nm=step,samples=len(requests),**power,**extra,
                missed=1-exact,quadrature_error=intercepted-exact,
                balance_error=intercepted-sum(power.values()))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(propagate(**json.load(sys.stdin)),allow_nan=False))
