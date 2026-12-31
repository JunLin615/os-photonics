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
    width,height = plane.get("active_nm",(dx,dy))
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
        cu,cv = plane.get("carrier_uv",(0,0))
        window = width*height*np.sinc((c*radial-cu/wave)*width)*np.sinc((s*radial-cv/wave)*height)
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


def open_power(drive, differences, *, polar, azimuth):
    """Coherent radiation into both bench hemispheres split at the drive plane."""
    import numpy as np
    from .aperture_path import _basis

    plane = drive["plane"]
    incident = hemisphere(plane,polar,azimuth)
    n = plane.get("n",1)
    wave = plane["wavelength_nm"]/n
    phi = np.arange(azimuth)*(tau/azimuth)
    nodes,weights = np.polynomial.legendre.leggauss(polar)
    mu = (1+nodes[:,None])/2
    radius = np.sqrt(1-mu**2)
    charts = np.stack([radius*np.cos(phi),radius*np.sin(phi),np.broadcast_to(mu,(polar,azimuth))],axis=-1)
    charts = np.concatenate((charts,charts*[1,1,-1]))
    directions = charts.reshape(-1,3) @ _basis(drive["frame"])
    amplitude = np.zeros_like(directions,dtype=complex)
    origin = np.asarray(drive["frame"]["origin_nm"])
    for item in [drive,*differences]:
        p,frame = item["plane"],item["frame"]
        u,v,normal = np.asarray(_basis(frame))
        cosine = directions @ normal
        keep = cosine>0
        d = directions[keep]
        a,b = d @ u/wave,d @ v/wave
        dx,dy = p["dx_nm"],p["dy_nm"]
        width,height = p.get("active_nm",(dx,dy))
        raw = np.asarray([p["ex"],p["ey"]])
        field = (raw[...,0]+1j*raw[...,1])*p["field_unit_v_m"]
        rows,cols = field.shape[1:]
        x = np.exp(-1j*tau*np.outer(a*dx,np.arange(cols)))
        y = np.exp(-1j*tau*np.outer(b*dy,np.arange(rows)))
        ex,ey = np.einsum("dji,ai,aj->da",field,x,y,optimize=True)
        phase = np.exp(-1j*tau*(d @ (frame["origin_nm"]-origin))/wave)
        cu,cv = p.get("carrier_uv",(0,0))
        window = width*height*np.sinc((a-cu/wave)*width)*np.sinc((b-cv/wave)*height)
        # mu times the transverse Maxwell field, regular at grazing.
        tangent = ex[:,None]*u+ey[:,None]*v
        amplitude[keep] += (phase*window)[:,None]*(
            cosine[keep,None]*tangent-(wave*(a*ex+b*ey))[:,None]*normal)
    norm = (abs(amplitude)**2).sum(axis=1).reshape(2,polar,azimuth)
    powers = norm.mean(axis=2) @ (weights/2)*(tau*1e-18*n/(2*376.730313*wave**2))
    front,back = map(float,powers)
    return dict(drive_W=incident,forward_W=front,reverse_W=back,
                difference_W=fsum([incident,-front,-back]),polar=polar,azimuth=azimuth)


def local_sheet(front, back, forward, reverse):
    """Signed two-port loss under a local normal plane-wave approximation."""
    import numpy as np

    def watts(plane):
        raw = np.array([plane["ex"],plane["ey"]])
        area = plane["dx_nm"]*plane["dy_nm"]*1e-18
        return (np.sum(raw**2,axis=(0,3))*area*plane["field_unit_v_m"]**2
                *plane.get("n",1)/(2*376.730313))

    f,b,t,r = map(watts,(front,back,forward,reverse))
    loss = (f-t)+(b-r)
    return dict(front_W=float(f.sum()),back_W=float(b.sum()),
                forward_W=float(t.sum()),reverse_W=float(r.sum()),
                signed_loss_W=float(loss.sum()),pixel_loss_W=loss.tolist())


def angular_sheet(front, back, forward, reverse, shape):
    """Finite-window tangential fields with propagating spectral admittance."""
    import numpy as np
    ny,nx = np.shape(front["ex"])[:2]
    if (not isinstance(shape,list) or len(shape)!=2 or
            any(type(i)!=int or i<n for i,n in zip(shape,(ny,nx)))):
        raise ValueError("screen FFT must cover all pixels")
    n = front.get("n",1)
    wave = front["wavelength_nm"]/n
    u,v = np.meshgrid(np.fft.fftfreq(shape[1],front["dx_nm"])*wave,
                      np.fft.fftfreq(shape[0],front["dy_nm"])*wave)
    w2 = 1-u*u-v*v
    keep = w2>0
    w = np.sqrt(np.maximum(0,w2))
    area = front["dx_nm"]*front["dy_nm"]*1e-18
    scale = area*n/(2*376.730313)
    omitted = {}

    def pair(plane,key):
        raw = np.array([plane["ex"],plane["ey"]])
        e = (raw[...,0]+1j*raw[...,1])*plane["field_unit_v_m"]
        a = np.fft.fft2(e,s=shape,axes=(-2,-1))
        total = np.linalg.norm(a)
        omitted[key] = float(np.linalg.norm(a[:,~keep])/total) if total else 0.
        # Tangential admittance maps E to Z0/n (Hy,-Hx) for a +z wave.
        longitudinal = np.divide(u*a[0]+v*a[1],w,out=np.zeros_like(a[0]),where=keep)
        y = w*a+np.array([u,v])*longitudinal
        return e,np.fft.ifft2(y)[:,:ny,:nx]

    def flux(e,h):
        return scale*np.sum((e*h.conj()).real,axis=0)

    f,b,t,r = [pair(p,key) for p,key in zip((front,back,forward,reverse),
                                            ("front","back","forward","reverse"))]
    loss = flux(f[0]+r[0],f[1]-r[1])-flux(t[0]+b[0],t[1]-b[1])
    return dict(fft_shape=shape,omitted_norm_fraction=omitted,
                front_W=float(flux(*f).sum()),back_W=float(flux(*b).sum()),
                forward_W=float(flux(*t).sum()),reverse_W=float(flux(*r).sum()),
                signed_loss_W=float(loss.sum()),pixel_loss_W=loss.tolist())
