"""Finite angular beams and two finite flux receivers on a coated wedge."""
import json
import sys
from math import isfinite, pi
from .finite_aperture import _number, _pair

try:
    import numpy as np
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    np = None

from . import session


def _film(run, wavelength, pol, n, out, layers, q):
    if np.any(np.abs(q) >= min(n, out)):
        raise ValueError("all glass and external waves must propagate")
    requests = [dict(task="film", wavelength_nm=wavelength, polarization=pol,
                     incident_n=n, substrate_n=out, layers=layers, angle_deg=float(angle))
                for angle in np.degrees(np.arcsin(q/n))]
    rows = [row["result"] for row in run(requests)]
    r, t = (np.array([complex(*row[key]) for row in rows]) for key in ("r", "t"))
    return r, t*np.sqrt(_y(out,q,pol)/_y(n,q,pol))


def _y(n, q, pol):
    z = np.sqrt(n*n-q*q)
    return z if pol == "s" else n*n/z


def _flux(paths, slit, mu):
    # Integrate E H* over the surface segment. Each path carries a
    # quadrature weight in its own transverse momentum coordinates.
    lo, hi = slit
    width, center = hi-lo, (hi+lo)/2
    rows = [(k, a*np.exp(1j*k*center)/np.sqrt(y), y) for k,a,y in paths]
    gram = np.empty((len(paths), len(paths)))
    for i,(k,e,y) in enumerate(rows):
        for j,(p,f,z) in enumerate(rows[:i+1]):
            total = 0.
            for start in range(0,len(k),512):
                part = slice(start,start+512)
                kernel = np.sinc((k[part,None]-p)*width/(2*pi))
                eh = (e[part,None]*f.conj()).real*(y[part,None]+z)/2
                total += np.sum(kernel*eh)
            gram[i,j] = gram[j,i] = total*width/(2*pi)
    if mu is None:
        # Lag coefficients of the full and last-order-deleted powers.
        def coefficients(matrix):
            return [np.trace(matrix,offset=i)*(2 if i else 1) for i in range(len(paths))]
        return coefficients(gram), coefficients(gram[:-1,:-1])
    order = np.arange(len(paths))
    weights = mu[:,None,None] ** np.abs(order[:,None]-order)
    return (weights*gram).sum(axis=(1,2)), (weights[:,:-1,:-1]*gram[:-1,:-1]).sum(axis=(1,2))


def _profile(spec, x, front, rear):
    if (set(spec)!={"source","x_nm","thickness_nm","beamlets","width_ratio"} or
            not isinstance(spec["source"],str) or not spec["source"].strip()):
        raise ValueError("declare deposition profile source, grid, beamlets and width ratio")
    nodes = np.asarray(spec["x_nm"],float)
    values = np.asarray(spec["thickness_nm"],float)
    if (nodes.ndim!=1 or len(nodes)<2 or not np.all(np.isfinite(nodes))
            or not np.all(np.diff(nodes)>0) or values.shape!=(len(nodes),len(front)+len(rear))
            or not values.size or not np.all(np.isfinite(values)&(values>0))
            or min(x)<nodes[0] or max(x)>nodes[-1]):
        raise ValueError("require positive layer thicknesses covering all beamlet centres")
    return np.stack([np.interp(x,nodes,col) for col in values.T],axis=1)


def _exit(path,screen,k,n,pol):
    """Prescribed Fourier mask on transmitted unit-flux waves in rear coordinates."""
    if screen is None:
        return path
    if (set(screen)!={"source","terms","distance_nm"} or not isinstance(screen["source"],str)
            or not screen["source"].strip() or not _number(screen["distance_nm"])
            or screen["distance_nm"]<0 or not screen["terms"]):
        raise ValueError("give sourced exit harmonics and a nonnegative normal distance")
    p,a,_ = path
    waves,amps = [],[]
    total = 0.
    for term in screen["terms"]:
        if (set(term)!={"gradient_rad_nm","coefficient"} or not _number(term["gradient_rad_nm"])
                or not _pair(term["coefficient"])):
            raise ValueError("give a phase gradient and complex coefficient per harmonic")
        value = complex(*term["coefficient"])
        total += abs(value)
        h = p+term["gradient_rad_nm"]
        if total>1 or np.any(abs(h)>=k*n):
            raise ValueError("require contractive exit mask and propagating orders")
        kz = np.sqrt((k*n-h)*(k*n+h))
        waves.append(h)
        amps.append(a*value*np.exp(1j*screen["distance_nm"]*kz))
    h = np.concatenate(waves)
    return h,np.concatenate(amps),_y(n,h/k,pol)


def _face(run, screen, wavelength, pol, start, end, layers, d, slope, npts, pad, *,
          reverse=False, launch=False):
    """Return a local strip operator. Depths use deposition file order."""
    if screen is not None:
        if (set(screen) != {"source", "edges_nm", "thickness_nm", "q_range"}
                or not isinstance(screen["source"], str) or not screen["source"].strip()
                or not _pair(screen["q_range"])):
            raise ValueError("give sourced finite strips and output q interval")
        edges = np.asarray(screen["edges_nm"], float)
        depths = np.asarray(screen["thickness_nm"], float)
        low, high = screen["q_range"]
        if (edges.ndim != 1 or len(edges)<2 or not np.all(np.isfinite(edges))
                or not np.all(np.diff(edges)>0) or min(d+edges*slope)<=0
                or depths.shape != (len(edges)-1,len(layers))
                or not np.all(np.isfinite(depths) & (depths>0))
                or not -min(start,end)<low<high<min(start,end)):
            raise ValueError("check strip coverage, thicknesses and propagating q range")
        dq = (high-low)/npts
        if max(abs(low-pad*dq),abs(high+pad*dq)) >= min(start,end):
            raise ValueError("expanded q interval must propagate at both ports")
        p = low+(np.arange(-pad,npts+pad)+.5)*dq
        reference = sum(layer["thickness_nm"] for layer in layers)
    k = 2*pi/wavelength
    previous = None

    def apply(q, incoming):
        nonlocal previous
        if screen is None:
            stack = layers[::-1] if reverse else layers
            r,t = _film(run,wavelength,pol,start,end,stack,q)
            return q,incoming*r,incoming*t
        # After the first pass the incident grid repeats. Reuse the two
        # complex angular operators, never a previously illuminated field.
        if previous is None or not np.array_equal(previous[0],q):
            delta = k*(q[None,:]-p[:,None])
            R = np.zeros(delta.shape,complex)
            T = np.zeros_like(R)
            cache = {}
            for left,right,row in zip(edges,edges[1:],map(tuple,depths)):
                if row not in cache:
                    stack = [dict(layer,thickness_nm=float(z)) for layer,z in zip(layers,row)]
                    if reverse:
                        stack.reverse()
                    r,t = _film(run,wavelength,pol,start,end,stack,q)
                    # Glass interfaces stay fixed. The entrance offset is
                    # crossed twice by prompt reflection, once by transmission.
                    external = start if launch else end
                    phase = np.exp(1j*k*np.sqrt(external**2-q*q)*(reference-sum(row)))
                    cache[row] = (r*phase**2 if launch else r),t*phase
                r,t = cache[row]
                width = right-left
                kernel = (dq*width/wavelength*np.sinc(delta*width/(2*pi))
                          * np.exp(.5j*delta*(left+right)))
                R += kernel*r
                T += kernel*t
            previous = q,R,T
        _,R,T = previous
        return p,R@incoming,T@incoming
    return apply


def _diffract(run, front_screen, rear_screen, wavelength, pol, n, glass, out, front, rear,
              d, tilt, q, a, count, slits, mu, exit_mask, pads):
    """Alternating apertures in each face's own tangent coordinates."""
    k = 2*pi/wavelength
    slope = np.tan(tilt)
    launch = _face(run,front_screen,wavelength,pol,n,glass,front,d,slope,len(q),pads[0],launch=True)
    inward = _face(run,front_screen,wavelength,pol,glass,n,front,d,slope,len(q),pads[0],reverse=True)
    outward = _face(run,rear_screen,wavelength,pol,glass,out,rear,d,np.sin(tilt),len(q),pads[1])

    def cross(tangent, amplitude, returning=False):
        v = np.arcsin(tangent/glass)
        u = v+tilt
        if np.max(abs(u)) >= pi/2:
            raise ValueError("internal beam misses opposite face")
        axial = np.cos(u if returning else v)
        phase = np.exp(1j*k*d*glass*axial)
        return glass*np.sin(u),amplitude*phase*np.sqrt(np.cos(u)/np.cos(v))

    h,R,a = launch(q,a)
    reflected = [(k*h,R,_y(n,h,pol))]
    transmitted = []
    for j in range(count+1):
        p,r,t = outward(*cross(h,a))
        transmitted.append(_exit((k*p,t,_y(out,p,pol)),exit_mask,k,out,pol))
        if j<count:
            h,a,R = inward(*cross(p,r,returning=True))
            reflected.append((k*h,R,_y(n,h,pol)))
    return np.array([_flux(paths,slit,mu) for paths,slit in
                     zip((reflected,transmitted),slits)])


def _beam(run, npts, count, n, glass, out, front, rear, d, tilt, slits, mu, profile, exit_mask, rear_screen, front_screen, pads, *,
          wavelength_nm, angle_deg, polarization, waist_nm, power_W, x_nm=0):
    if (polarization not in ("s","p") or not -90 < angle_deg < 90
            or not all(isfinite(v) and v>0 for v in (wavelength_nm, waist_nm, power_W))
            or not isfinite(x_nm)):
        raise ValueError("expected propagating s/p beam, positive wavelength, waist and watts")
    w, pol, k = waist_nm, polarization, 2*pi/wavelength_nm
    u = (np.arange(npts)+.5)*16/npts-8
    ratio = 1.
    if profile is not None:
        ratio,number = profile["width_ratio"],profile["beamlets"]
        if not 0<ratio<1 or type(number)!=int or number<3 or number%2!=1:
            raise ValueError("use an odd beamlet count >=3 and width ratio inside (0,1)")
        u /= ratio
    q = n*np.sin(np.radians(angle_deg)) + u/(k*w)
    du = 16/(npts*w*ratio)
    a = np.exp(-u*u/4 - 1j*u*x_nm/w)
    a *= np.sqrt(power_W*du/np.vdot(a,a).real)
    centres = None
    if profile is not None:
        # Convolve a narrower Gaussian with the centre distribution.
        offset = np.linspace(-5,5,number)
        centres = x_nm+w*np.sqrt(1-ratio**2)*offset
        weights = np.exp(-offset**2)
        weights /= weights.sum()
        parts = weights[:,None]*np.exp(-.25*(ratio*u)**2-1j*np.outer(centres/w,u))
        parts *= np.sqrt(power_W*du/np.vdot(parts.sum(axis=0),parts.sum(axis=0)).real)
        a = parts

    def coat(start,end,stack,tangent,reverse=False,back=False):
        if profile is None:
            return _film(run,wavelength_nm,pol,start,end,stack,tangent)
        depths = _profile(profile,centres,front,rear)
        if back:
            depths = depths[:,len(front):]
        else:
            depths = depths[:,:len(front)]
            if reverse:
                depths = depths[:,::-1]
        cache = {}
        for row in map(tuple,depths):
            if row not in cache:
                local = [dict(layer,thickness_nm=float(z)) for layer,z in zip(stack,row)]
                cache[row] = _film(run,wavelength_nm,pol,start,end,local,tangent)
        return np.asarray([cache[tuple(row)] for row in depths]).transpose(1,0,2)

    def combine(field):
        return field if profile is None else field.sum(axis=0)

    if rear_screen is not None or front_screen is not None:
        return _diffract(run,front_screen,rear_screen,wavelength_nm,pol,n,glass,out,
                         front,rear,d,tilt,q,a,count,slits,mu,exit_mask,pads)
    r,t = coat(n,glass,front,q)
    reflected = [(k*q,combine(a*r),_y(n,q,pol))]
    transmitted = []
    b0 = np.arcsin(q/glass)
    a *= t
    # Guard the geometrical footprint against crossing the wedge apex.
    x = np.array([[x_nm-4*w],[x_nm+4*w]])
    if profile is not None:
        x = np.array([[min(centres)-4*w*ratio],[max(centres)+4*w*ratio]])
        chief = np.arcsin(n*np.sin(np.radians(angle_deg))/glass)
    slope = np.tan(tilt)
    for j in range(count+1):
        b = b0 + 2*j*tilt
        v = b + tilt
        c = v + tilt
        if np.max(np.abs([b,v] if j == count else [b,v,c])) >= pi/2:
            raise ValueError("a retained path misses the next face")
        height = (d+x*slope)/(1-slope*np.tan(b))
        if np.any(height <= 0):
            raise ValueError("geometric footprint crosses wedge apex")
        if j < count:
            x = x+height*(np.tan(b)+np.tan(c))
        # Reference origins are (0,0) and (0,d). Rotating the integration
        # variable from q to glass*sin(v) changes dk by cos(v)/cos(b0).
        a *= np.exp(1j*k*d*glass*np.cos(b))
        p = glass*np.sin(v)
        if profile is not None:
            ray = chief+2*j*tilt
            depth = (d+centres*slope)/(1-slope*np.tan(ray))
            centres = centres+depth*np.tan(ray)
        r, t = coat(glass,out,rear,p,back=True)
        path = k*p,combine(a*t)*np.sqrt(np.cos(v)/np.cos(b0)),_y(out,p,pol)
        transmitted.append(_exit(path,exit_mask,k,out,pol))
        if j == count:
            break
        a *= r*np.exp(1j*k*d*glass*np.cos(c))
        h = glass*np.sin(c)
        if profile is not None:
            centres = centres+depth*np.tan(ray+2*tilt)
        r, t = coat(glass,n,front[::-1],h,reverse=True)
        reflected.append((k*h,combine(a*t)*np.sqrt(np.cos(c)/np.cos(b0)),_y(n,h,pol)))
        a *= r
    return np.array([_flux(paths,slit,mu) for paths,slit in
                     zip((reflected,transmitted),slits)])


def _media(run, beams, **specs):
    # Use the same dispersion laws, validity limits and provenance checks
    # as the coating kernel, before any Snell or phase calculation.
    waves = [beam["wavelength_nm"] for beam in beams]
    rows = [dict(wavelength_nm=w) for w in waves]
    for key, spec in specs.items():
        data = run(dict(task="materials", material=spec, wavelengths_nm=waves))
        for row, sample in zip(rows, data["result"]["samples"]):
            n,k = sample["index"]
            if k != 0:
                raise ValueError(f"{key} must be transparent at {row['wavelength_nm']} nm")
            row[key] = n
    return rows


def _records(*, source, substrate_n, substrate_thickness_nm, wedge_deg, beams,
          slit_R_nm, slit_T_nm, coherence, atol_W, incident_n=1, exit_n=1,
          layers=(), back_layers=(), samples=64, returns=6, profile=None, exit_mask=None, rear_screen=None,
          front_screen=None, q_padding=None):
    """coherence=None requests polynomial coefficients for continuous studies."""
    slits = (slit_R_nm,slit_T_nm)
    mu = np.asarray([0] if coherence is None else coherence,dtype=float)
    if (not isinstance(source,str) or not source.strip() or not beams
            or not all(isfinite(v) and v>0 for v in
                       (substrate_thickness_nm,atol_W))
            or not -90 < wedge_deg < 90 or mu.ndim != 1 or not len(mu)
            or not np.all((0<=mu)&(mu<=1))
            or not all(isfinite(a) and isfinite(b) and a<b for a,b in slits)
            or type(samples)!=int or not 16<=samples<=512 or samples%2
            or type(returns)!=int or not 1<=returns<=32):
        raise ValueError("invalid geometry, coherence, slits, source, samples, returns or tolerance")
    tilt = np.radians(wedge_deg)
    if any(substrate_thickness_nm+x*slope <= 0
           for slit,slope in zip(slits,(np.tan(tilt),np.sin(tilt))) for x in slit):
        raise ValueError("slit crosses wedge apex")
    if coherence is None:
        mu = None
    if (rear_screen is not None or front_screen is not None) and profile is not None:
        raise ValueError("choose either screens or beamlet profiles")
    if q_padding is None:
        q_padding = {}
    if not isinstance(q_padding,dict) or set(q_padding)-{"front","rear"}:
        raise ValueError("provide q_padding by face")
    pads = (q_padding.get("front",0),q_padding.get("rear",0))
    for screen,pad in zip((front_screen,rear_screen),pads):
        if (type(pad)!=int or pad<0 or pad%2 or samples+2*pad>512
                or (pad and screen is None)):
            raise ValueError("use even padding on finite faces with at most 512 total directions")
    records = []
    with session() as run:
        media = _media(run, beams, incident_n=incident_n, substrate_n=substrate_n, exit_n=exit_n)
        for beam, row in zip(beams, media):
            def trace(m, padding):
                return _beam(run,m,returns,row["incident_n"],row["substrate_n"],row["exit_n"],
                             layers,back_layers,substrate_thickness_nm,tilt,slits,mu,profile,
                             exit_mask,rear_screen,front_screen,padding,**beam)
            fine = trace(samples,pads)
            coarse = trace(samples//2,tuple(p//2 for p in pads))
            record = [fine[:,0],fine[:,0]-coarse[:,0],fine[:,0]-fine[:,1]]
            if any(pads):
                # Telescope the signed polynomial changes in a fixed order:
                # original windows -> wider front -> wider front and rear.
                middle = trace(samples,(pads[0],0)) if pads[1] else fine
                base = trace(samples,(0,0)) if pads[0] else middle
                record.extend([middle[:,0]-base[:,0],fine[:,0]-middle[:,0]])
                row["q_padding"] = q_padding
            records.append(record)
    if not np.all(np.isfinite(records)):
        raise ValueError("nonfinite flux")
    if profile is not None:
        for row in media:
            row["profile"] = profile
    if exit_mask is not None:
        for row in media:
            row["exit_mask"] = exit_mask
    if rear_screen is not None:
        for row in media:
            row["rear_screen"] = rear_screen
    if front_screen is not None:
        for row in media:
            row["front_screen"] = front_screen
    return np.asarray(records), media


def solve(*, source, substrate_n, substrate_thickness_nm, wedge_deg, beams,
          slit_R_nm, slit_T_nm, coherence, atol_W, incident_n=1, exit_n=1,
          layers=(), back_layers=(), samples=64, returns=6, profile=None, exit_mask=None, rear_screen=None,
          front_screen=None, q_padding=None):
    """Sum mutually incoherent beam watts at each round-trip coherence."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if coherence is None:
        raise ValueError("expected coherence list")
    records, media = _records(source=source,substrate_n=substrate_n,
                       substrate_thickness_nm=substrate_thickness_nm,wedge_deg=wedge_deg,
                       beams=beams,slit_R_nm=slit_R_nm,slit_T_nm=slit_T_nm,coherence=coherence,
                       atol_W=atol_W,incident_n=incident_n,exit_n=exit_n,layers=layers,
                       back_layers=back_layers,samples=samples,returns=returns,profile=profile,exit_mask=exit_mask,
                       rear_screen=rear_screen,front_screen=front_screen,q_padding=q_padding)
    records[:,1:] = abs(records[:,1:])
    mu = np.asarray(coherence,dtype=float)
    powers, *changes = np.sum(records,axis=0)
    total = sum(changes)
    labels = ("grid_change_W","order_change_W","front_window_change_W","rear_window_change_W")
    def ports(v):
        return dict(slit_R_W=float(v[0]),slit_T_W=float(v[1]))
    cases = [dict(coherence=float(m), **ports(powers[:,i]),
                  **{key:v[:,i].tolist() for key,v in zip(labels,changes)},
                  by_beam=[ports(r[0][:,i]) for r in records],
                  status="sampled" if max(total[:,i])<=atol_W else "unresolved")
             for i,m in enumerate(mu)]
    return dict(source=source, incident_W=sum(b["power_W"] for b in beams),
                media_by_beam=media, cases=cases, samples=samples, returns=returns, atol_W=atol_W,
                status="sampled" if all(c["status"]=="sampled" for c in cases) else "unresolved")


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
