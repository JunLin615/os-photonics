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
    if not isinstance(stack["substrate_n"],(list,dict)):
        raise ValueError("supply an absorbing material or [n,k] with strictly positive k")
    run = solve(dict(stack,task="oblique",source=source,
                     excitation=dict(source=source,jones=jones,integral=True)))["result"]
    profile = run["profile"]
    n = stack.get("incident_n",1)
    theta = radians(stack.get("angle_deg",0))
    s = n*sin(theta)
    if run.get("exit_kind")!="absorbing_halfspace":
        raise ValueError("substrate must be absorbing at this wavelength")
    eps = complex(*run["exit_index"])**2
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


def _shift(alpha, size):
    # Conditional exponential centroid inside any cell, subtracted
    # from its midpoint. Series avoids subtracting two large terms.
    u = alpha*size
    if u<.05:
        return size*u*(1/12-u*u*(1/720-u*u/30240))
    return size*(.5-1/u+(1/expm1(u) if u<50 else 0.))


def plan(window, *, k_W_mK, tolerance_K):
    """Choose a grid for the 1D insulated entrance / fixed exit temperature model."""
    if not all(type(v) in (float,int) and isfinite(v) and v>0 for v in (k_W_mK,tolerance_K)):
        raise ValueError("positive conductivity and temperature error budget required")
    grid = window["grid"]
    x,y,dz = grid["spacing_m"]
    length = dz*grid["shape"][2]
    alpha = window["optical"]["decay_per_nm"]*1e9
    slope = window["mapped_heat_W"]/(k_W_mK*x*y)
    if not isfinite(slope*length):
        raise ValueError("unresolved temperature scale")
    def bias(n):
        return slope*_shift(alpha,length/n)
    lo,hi = 0,4096
    if bias(hi)>tolerance_K:
        return dict(status="unresolved",limit_cells=hi,bias_K=bias(hi))
    while hi-lo>1:
        mid = (lo+hi)//2
        if bias(mid)<=tolerance_K:
            hi = mid
        else:
            lo = mid
    return dict(status="resolved",cells=hi,bias_K=bias(hi),
                previous_bias_K=bias(lo) if lo else None,
                entrance_rise_K=slope*(length/2+_shift(alpha,length)))


def slab(case, *, width_m, depth_nm, cells, heat_fraction, conversion_source):
    """Uniform square patch, specified fraction thermalized inside the window only."""
    if not (type(cells) is int and 1<=cells<=4096 and
            all(type(x) in (int,float) and isfinite(x) for x in (width_m,depth_nm,heat_fraction))
            and width_m>0 and depth_nm>0 and 0<=heat_fraction<=1
            and isinstance(conversion_source,str) and conversion_source.strip()):
        raise ValueError("require positive dimensions, cell count and sourced local heat fraction")
    edges = [depth_nm*(j/cells) for j in range(cells+1)]
    out = absorption(**dict(case,edges_nm=edges))
    dz = 1e-9*depth_nm/cells
    volume = width_m*width_m*dz
    if not isfinite(volume) or volume<=0:
        raise ValueError("unresolved cell volume")
    loads = [heat_fraction*w/volume for w in out["bins_W"]]
    if not all(map(isfinite,loads)):
        raise ValueError("unresolved source density")
    grid = dict(frame="bench",origin_m=[0.,0.,0.],shape=[1,1,cells],
                spacing_m=[width_m,width_m,dz],generation_W_m3=loads)
    covered = fsum(out["bins_W"])
    shift = _shift(out["decay_per_nm"]*1e9,dz)
    return dict(centroid_shift_m=shift if covered*heat_fraction else None,optical=out,conversion_source=conversion_source,heat_fraction=heat_fraction,
                mapped_heat_W=covered*heat_fraction,other_in_window_W=covered*(1-heat_fraction),
                grid=grid)


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(absorption(**json.load(sys.stdin)),allow_nan=False))
