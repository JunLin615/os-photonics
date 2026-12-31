"""Zero-extended tangential scattering on a finite homogeneous film."""
from math import asin, degrees, tau
from cmath import exp

from . import solve
from .finite_aperture import _number


def prepare(screen, plane):
    import numpy as np

    spec = screen["angular_coating"]
    if (not isinstance(spec, dict) or set(spec) != {"source", "layers", "fft_shape"}
            or not isinstance(spec["source"], str) or not spec["source"].strip()):
        raise ValueError("angular_coating needs source, layers and fft_shape")
    size = spec["fft_shape"]
    shape = screen["shape"]
    if (any(not isinstance(s,list) or len(s)!=2 or any(type(x) is not int or x<=0 for x in s)
            for s in (shape,size)) or any(p < n for p,n in zip(size,shape))
            or any(not _number(screen[k]) or screen[k]<=0 for k in ("dx_nm","dy_nm"))):
        raise ValueError("supply positive pitches and fft_shape at least as large as the screen")
    wave = plane["wavelength_nm"]
    n = plane.get("n",1)
    u,v = np.meshgrid(np.fft.fftfreq(size[1],screen["dx_nm"])*wave/n,
                      np.fft.fftfreq(size[0],screen["dy_nm"])*wave/n)
    rho = np.hypot(u,v)
    keep = rho < 1
    radii, inverse = np.unique(rho[keep],return_inverse=True)
    angles = [degrees(asin(r)) for r in radii]
    inputs = [dict(task="filmports", wavelength_nm=wave, incident_n=n, substrate_n=n,
                   polarization=p, angle_deg=a, layers=spec["layers"], incident=[[1,0],[0,0]])
              for a in angles for p in ("p","s")]
    responses = [x["result"] for x in solve(inputs)]
    depth = responses[0]["reference_planes_nm"][1]
    shifts = [exp(-1j*tau*n*(1-r*r)**.5*depth/wave) for r in radii]
    # Unit p and s directions projected and renormalized in the sheet chart.
    c = np.divide(u,rho,out=np.ones_like(u),where=rho!=0)[keep]
    s = np.divide(v,rho,out=np.zeros_like(v),where=rho!=0)[keep]
    omitted = {}
    record = dict(angular_coating=spec, angles_deg=angles, depth_nm=depth,
                  omitted_bins=int((~keep).sum()), last_omitted_norm_fraction=omitted)

    def block(i,j,name):
        factors = np.array([[complex(*response["S"][i][j])*shift
                             for response in responses[2*k:2*k+2]]
                            for k,shift in enumerate(shifts)])
        p_coeff, s_coeff = factors[inverse].T

        def apply(field):
            raw = np.array([field["ex"],field["ey"]])
            spec = np.fft.fft2(raw[...,0]+1j*raw[...,1], s=size, axes=(-2,-1))
            norm = np.linalg.norm(spec)
            omitted[name] = float(np.linalg.norm(spec[:,~keep])/norm) if norm else 0.
            x,y = spec[:,keep]
            p = p_coeff*(c*x+s*y)
            t = s_coeff*(c*y-s*x)
            spec[:,~keep] = 0
            spec[:,keep] = [c*p-s*t,s*p+c*t]
            values = np.fft.ifft2(spec)[:,:shape[0],:shape[1]]
            ex,ey = np.stack((values.real,values.imag),axis=-1).tolist()
            return dict(field,ex=ex,ey=ey)
        return apply

    return (block(1,0,"t_front"),block(1,1,"r_back"),
            block(0,0,"r_front"),block(0,1,"t_back")), record
