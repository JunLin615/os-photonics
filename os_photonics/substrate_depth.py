"""Depth-resolved optical loss in a homogeneous isotropic half-space."""
from cmath import sqrt
from math import cos, exp, expm1, fsum, isfinite, pi, radians, sin

from os_photonics import solve


def absorption(*, source, incident_W, jones, stack, edges_nm):
    """Depth starts at the coating exit, positive along the outward normal into the load."""
    if set(stack)-{"wavelength_nm","angle_deg","incident_n","substrate_n","layers"}:
        raise ValueError("unexpected stack fields")
    if (not isinstance(edges_nm,list) or not 2<=len(edges_nm)<=4097
            or not all(type(x) in (float,int) and isfinite(x) for x in [incident_W,*edges_nm])
            or incident_W<=0 or edges_nm[0]!=0 or any(a>=b for a,b in zip(edges_nm,edges_nm[1:]))):
        raise ValueError("positive incident watts and increasing depths from zero required")
    if not isinstance(stack["substrate_n"],list):
        raise ValueError("supply [n,k] with strictly positive k")
    run = solve(dict(stack,task="oblique",source=source,
                     excitation=dict(source=source,jones=jones,integral=True)))["result"]
    profile = run["profile"]
    n = stack.get("incident_n",1)
    theta = radians(stack.get("angle_deg",0))
    s = n*sin(theta)
    eps = complex(*stack["substrate_n"])**2
    q = sqrt(eps-s*s)
    k0 = 2*pi/stack["wavelength_nm"]
    alpha = 2*k0*q.imag
    if not (isfinite(alpha) and alpha>0):
        raise ValueError("unresolved penetration length")

    # Unit incident normal flux. Independent check via electric loss
    # including the longitudinal p field in the isotropic absorber.
    p,h = map(lambda z: complex(*z),jones)
    u,v = p*sqrt(cos(theta)/n),h/sqrt(n*cos(theta))
    x,y = (complex(*a)*u+complex(*b)*v for a,b in run["t"])
    volume = k0*eps.imag*(abs(x)**2+abs(y)**2+abs(s*x/q)**2)/alpha
    T = profile["T"]
    if not isfinite(volume) or abs(volume-T)>1e-9*max(1e-10,T):
        raise ValueError("unresolved substrate flux and volume loss")

    entered = incident_W*T
    bins = [entered*exp(-alpha*a)*(-expm1(-alpha*(b-a)))
            for a,b in zip(edges_nm,edges_nm[1:])]
    tail = entered*exp(-alpha*edges_nm[-1])
    coating = incident_W*profile["A"]
    returned = incident_W*profile["R"]
    return dict(source=source,incident_W=incident_W,reflected_W=returned,coating_W=coating,
                substrate_W=entered,edges_nm=edges_nm,bins_W=bins,tail_W=tail,
                decay_per_nm=alpha,volume_minus_flux_W=incident_W*(volume-T),
                closure_W=fsum([returned,coating,*bins,tail,-incident_W]))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(absorption(**json.load(sys.stdin)),allow_nan=False))
