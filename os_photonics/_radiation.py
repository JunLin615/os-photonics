"""Propagating hemisphere power of a piecewise constant tangential boundary."""
from math import fsum, tau


def hemisphere(plane, polar, azimuth):
    import numpy as np
    if type(polar) is not int or type(azimuth) is not int or polar < 1 or azimuth < 4:
        raise ValueError("supply positive polar order and at least four azimuth samples")
    if plane is None:
        return 0.
    n = plane.get("n",1)
    wave = plane["wavelength_nm"]/n
    dx,dy = plane["dx_nm"],plane["dy_nm"]
    raw = np.asarray([plane["ex"],plane["ey"]])
    field = (raw[...,0]+1j*raw[...,1])*plane["field_unit_v_m"]
    rows,cols = field.shape[1:]
    phi = np.arange(azimuth)*(tau/azimuth)
    c,s = np.cos(phi),np.sin(phi)
    nodes,weights = np.polynomial.legendre.leggauss(polar)
    total = []
    for mu,weight in zip((nodes+1)/2,weights/2):
        radial = (1-mu*mu)**.5/wave
        u,v = c*radial*dx,s*radial*dy
        x = np.exp(-1j*tau*np.outer(u,np.arange(cols)))
        y = np.exp(-1j*tau*np.outer(v,np.arange(rows)))
        ex,ey = np.einsum("dji,ai,aj->da",field,x,y,optimize=True)
        p = c*ex+s*ey
        t = c*ey-s*ex
        window = dx*dy*np.sinc(u)*np.sinc(v)
        total.append(weight*tau*np.mean(window**2*(abs(p)**2+mu**2*abs(t)**2)))
    return fsum(total)*1e-18*n/(2*376.730313*wave**2)


def ledger(request,drive,front,back,forward,reverse):
    if not isinstance(request,dict) or set(request) != {"polar","azimuth"}:
        raise ValueError("radiation needs polar and azimuth counts")

    def power(plane):
        return hemisphere(plane,**request)

    source = power(drive)
    sheets = []
    for f,b,t,r in zip(front,back,forward,reverse):
        a,d,x,y = map(power,(f,b,t,r))
        sheets.append(dict(front_W=a,back_W=d,forward_W=x,reverse_W=y,
                           difference_W=fsum((a,d,-x,-y))))
    forward_gap = [source-sheets[0]["front_W"]]
    reverse_gap = []
    for left,right in zip(sheets,sheets[1:]):
        forward_gap.append(left["forward_W"]-right["front_W"])
        reverse_gap.append(right["reverse_W"]-left["back_W"])
    reflected = sheets[0]["reverse_W"]
    transmitted = sheets[-1]["forward_W"]
    gaps = fsum(forward_gap+reverse_gap)
    screens = fsum(row["difference_W"] for row in sheets)
    return dict(quadrature=request,drive_W=source,sheets=sheets,forward_gap_W=forward_gap,
                reverse_gap_W=reverse_gap,reflected_W=reflected,transmitted_W=transmitted,
                gaps_W=gaps,screens_W=screens,
                accounting_residual_W=fsum((source,-reflected,-transmitted,-gaps,-screens)))
