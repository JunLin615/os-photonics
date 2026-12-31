"""Open parallel impedance patches with flux-continuous rooftop currents."""
import json
import sys
from math import pi

from .aperture_path import _basis
from .finite_aperture import _number, _pair


def _mesh(sheets):
    # One scalar current per shared conducting edge, along +u or +v.
    edges, cells = [], []
    for layer,s in enumerate(sheets):
        x,y,z = s["offset_nm"]
        dx,dy = s["pitch_nm"]
        mesh = s["impedance_ohm"]
        if (not all(map(_number,(x,y,z,dx,dy,s["heat_fraction"])))
                or min(dx,dy)<=0 or not 0<=s["heat_fraction"]<=1
                or not isinstance(s["source"],str) or not s["source"].strip()
                or s["kind"] not in ("synthetic","measured","fitted")
                or not mesh or not mesh[0] or any(len(row)!=len(mesh[0]) for row in mesh)
                or layer and z<=sheets[layer-1]["offset_nm"][2]):
            raise ValueError("give sourced rectangular sheets in strictly increasing z")
        lookup = {}
        for j,row in enumerate(mesh):
            for i,value in enumerate(row):
                if value is None:
                    continue
                if not _pair(value) or value[0]<0 or not abs(complex(*value)):
                    raise ValueError("require passive nonzero impedance pairs or null")
                ids = []
                for a in range(2):
                    for sign in (-1,1):
                        r,c = j+sign*a,i+sign*(1-a)
                        if 0<=r<len(mesh) and 0<=c<len(row) and mesh[r][c] is not None:
                            key = a,max(j,r),max(i,c)
                            if key not in lookup:
                                lookup[key] = len(edges)
                                edges.append((layer,*key,x+(key[2]+a/2)*dx,
                                              y+(key[1]+(1-a)/2)*dy,z,dx,dy))
                            ids.append(lookup[key])
                if not ids:
                    raise ValueError("subdivide isolated conducting cells before solving")
                cells.append((layer,j,i,ids,complex(*value)*dx*dy/6))
        if not lookup:
            raise ValueError("empty sheet")
    return edges,cells


def _environment(np,media,positions,k0,rho,tm):
    """Tangential E response to unit negative current at each interface."""
    q = np.sqrt(media**2-rho**2+0j)
    if np.any(q==0):
        raise ValueError("grazing channel in background stack")
    adm = (media**2/q if tm else q)/376.730313
    # Unknowns: interface E and the two incoming gap waves. Propagate only
    # outgoing waves, so evanescent terms decay for either travel direction.
    m = len(positions)
    system = np.eye(3*m-2,dtype=complex)
    for i in range(m):
        system[i,i] = adm[i]+adm[i+1]
    for i,phase in enumerate(np.exp(1j*k0*q[1:-1]*np.diff(positions))):
        left,right = m+i,2*m-1+i
        system[i+1,left] = system[i,right] = -2*adm[i+1]
        system[left,i] = system[right,i+1] = -phase
        system[left,right] = system[right,left] = phase
    return np.linalg.solve(system,np.eye(len(system),m)),adm,q


def _volume(np,spec,positions):
    """Uniform midpoint cells, x fastest, in one finite spacer window."""
    gap = spec["gap"]
    shape = spec["shape_xyz"]
    origin = spec["corner_nm"]
    pitch = spec["pitch_nm"]
    if (set(spec)!={"gap","shape_xyz","corner_nm","pitch_nm","source","heat_fraction"}
            or type(gap)!=int or not 0<=gap<len(positions)-1
            or not isinstance(spec["source"],str) or not spec["source"].strip()
            or not _number(spec["heat_fraction"]) or not 0<=spec["heat_fraction"]<=1
            or any(len(v)!=3 for v in (shape,origin,pitch))
            or not all(type(v)==int and v>0 for v in shape)
            or not all(map(_number,origin)) or not all(_number(v) and v>0 for v in pitch)
            or origin[2]<positions[gap] or origin[2]+shape[2]*pitch[2]>positions[gap+1]):
        raise ValueError("supply sourced positive cells within one gap")
    indices = np.indices(shape[::-1]).reshape(3,-1)[::-1].T
    return origin+(indices+.5)*pitch


def slab_modes(*,media_n,thickness_nm,wavelength_nm,max_modes):
    """All strictly bound TE and TM poles of one transparent isotropic slab."""
    from math import sqrt,atan2
    if (len(media_n)!=3 or not all(_number(v) and v>0 for v in
            (*media_n,thickness_nm,wavelength_nm)) or type(max_modes)!=int or max_modes<1):
        raise ValueError("supply three transparent indices, positive lengths and a mode budget")
    a,n,b = media_n
    exterior = max(a,b)
    modes = []
    if n<=exterior:
        return modes
    for pol in ("TE","TM"):
        def phase(x):
            h = sqrt((n-x)*(n+x))
            value = 2*pi*thickness_nm/wavelength_nm*h
            for s in (a,b):
                decay = sqrt((x-s)*(x+s))
                value -= atan2(decay*((n/s)**2 if pol=="TM" else 1),h)
            return value
        # The core phase decreases strictly and both reflection lags increase.
        start = phase(exterior)
        order = 0
        while start>order*pi:
            if len(modes)>=max_modes:
                raise ValueError("increase max_modes to resolve the complete slab")
            lo,hi = exterior,n
            while lo<(mid:=(lo+hi)/2)<hi:
                if phase(mid)>order*pi:
                    lo = mid
                else:
                    hi = mid
            if lo==exterior or hi==n:
                raise ValueError("unresolved slab pole at a light line")
            modes.append(dict(polarization=pol,order=order,neff=[lo,hi]))
            order += 1
    return sorted(modes,key=lambda r:r["neff"])


def _layered(np,media,positions,k0,layer,axis,basis,waves,operator,roots,weights,
             directions,limit,apertures,iteration,cells,blocks,depth,panels,usage,cap,beams,splits,volume):
    drive = np.zeros(len(layer),complex)
    for wave in waves:
        side = 0 if wave["side"]=="front" else -1
        p = media[side].real*np.asarray(wave["k_uv"])
        rho = np.linalg.norm(p)
        u = p/rho if rho else np.array([1.,0.])
        field = np.array([complex(*a) for a in wave["E_uv_V_m"]])
        footprint = basis((p/media[0])[None])[0].conj()
        for tm,d in ((True,u),(False,[-u[1],u[0]])):
            response,adm,q = _environment(np,media,positions,k0,rho,tm)
            phase = k0*q[side]*positions[side]*(1 if side==0 else -1)
            drive += (2*adm[side]*np.exp(1j*phase)*(field@d)*response[layer,side]*
                      np.asarray(d)[axis]*footprint)

    # Split at each light line and pupil rim. Sine map cancels both
    # square-root endpoint singularities of the radial spectrum.
    lossy = np.any(media.imag)
    cuts = sorted({0.,*media.real,*apertures.values(),media.real.max()*np.hypot(1,limit)})
    if beams:
        cuts = sorted(set(cuts)|{b["na"] for b in beams})
    if panels>1:
        cuts = cuts[:-1]+np.linspace(cuts[-2],cuts[-1],panels+1)[1:].tolist()
    exterior = max(media[0].real,media[-1].real)
    poles = None
    if isinstance(splits,dict) and set(splits)=={"max_modes"}:
        poles = slab_modes(media_n=media.real.tolist(),thickness_nm=positions[-1].item()-positions[0].item(),
                           wavelength_nm=2*pi/k0,max_modes=splits["max_modes"])
        splits = []
        for a,b in zip(poles,poles[1:]):
            mid = (a["neff"][1]+b["neff"][0])/2
            if not a["neff"][1]<mid<b["neff"][0]:
                raise ValueError("unresolved separation of guided poles")
            splits.append(mid)
    if splits is not None:
        if (not depth or not isinstance(splits,list) or not all(map(_number,splits))
                or splits!=sorted(set(splits)) or any(not exterior<v<media.real.max() for v in splits)):
            raise ValueError("use ordered guided splits between exterior and peak indices with contour_depth")
        cuts = sorted(set(cuts)|set(splits))
    bounds = [exterior,*(splits or []),cuts[-1]]
    def samples(near):
        from bisect import bisect_right
        for lo,hi in zip(cuts,cuts[1:]):
            if lo>=exterior and not near:
                break
            band = bisect_right(bounds,lo)-1
            for t,w in zip(roots,weights):
                if cap is not None and usage["angular_samples"]+len(directions)>cap:
                    raise _Exhausted
                usage["angular_samples"] += len(directions)
                angle = pi*(1+t)/4
                u = np.sin(angle)**2
                rho = lo+(hi-lo)*u
                jac = hi-lo
                shadow = depth and lo>=exterior
                if shadow:
                    # Outgoing poles lie above the integration path for exp(-iwt).
                    # Return to the real axis between requested guided bands.
                    span = bounds[band+1]-bounds[band]
                    v = (rho-bounds[band])/span
                    rho -= 4j*depth*v*(1-v)
                    jac *= 1-4j*depth*(1-2*v)/span
                measure = w*jac*pi/4*np.sin(2*angle)*rho*(k0/(2*pi))**2*2*pi/len(directions)
                f = basis(directions*(rho/media[0]))
                test = basis(directions*(rho.conjugate()/media[0])) if shadow else f
                for tm,d in ((True,directions),(False,directions[:,::-1]*[-1,1])):
                    response,adm,q = _environment(np,media,positions,k0,rho,tm)
                    yield rho,measure,f*d[:,axis],response,adm,test*d[:,axis] if shadow else None,d,q,band,tm

    m = len(positions)
    def background(rho,d,q,response,adm):
        incoming = np.zeros((len(d),2),complex)
        for b in beams:
            if rho>=b["na"]:
                continue
            side = 0 if b["side"]=="front" else -1
            sign = 1 if side==0 else -1
            phase = sign*q[side]*(positions[side]-b["center_nm"][2])-rho*(directions@b["center_nm"][:2])
            radius = b["radius_nm"]
            amp = pi*radius**2*np.exp(-(.5*k0*rho*radius)**2+1j*k0*phase)
            incoming[:,side] += amp*(d@np.array([complex(*v) for v in b["E_uv_V_m"]]))
        return incoming,(2*incoming*adm[[0,-1]])@response[:,[0,-1]].T

    if beams:
        for rho,w,f,response,adm,_,d,q,_,_ in samples(False):
            _,bare = background(rho,d,q,response,adm)
            drive += w*np.sum(f.conj()*bare[:,layer],axis=0)

    rows = [np.flatnonzero(layer==i) for i in range(len(positions))]
    if iteration is None:
        for rho,w,f,response,_,test,_,_,_,_ in samples(True):
            for i,ids in enumerate(rows):
                operator[ids] += ((f if test is None else test)[:,ids].conj().T@f)*(w*response[i,layer])
        current = np.linalg.solve(operator,drive)
        residual = operator@current-drive
        diagnostics = {}
    else:
        try:
            from scipy.sparse.linalg import LinearOperator,gmres
        except ImportError:
            return dict(status="missing_dependency",package="scipy")
        def apply(vector):
            out = np.zeros_like(drive)
            for (_,_,_,ids,_),block in zip(cells,blocks):
                out[ids] += block@vector[ids]
            for _,w,f,response,_,test,_,_,_,_ in samples(True):
                sources = np.stack([f[:,ids]@vector[ids] for ids in rows],axis=1)
                field = sources@response[:len(rows)].T
                for i,ids in enumerate(rows):
                    out[ids] += (f if test is None else test)[:,ids].conj().T@(w*field[:,i])
            return out
        size = len(layer)
        steps = []
        current,info = gmres(LinearOperator((size,size),matvec=apply,dtype=complex),drive,
            restart=iteration["restart"],maxiter=iteration["cycles"],
            atol=0.,rtol=iteration["rtol"],callback=steps.append,callback_type="pr_norm")
        residual = apply(current)-drive
        norm = np.linalg.norm(drive)
        diagnostics = dict(iteration=iteration,steps=len(steps),
                           relative_residual=float(np.linalg.norm(residual)/norm) if norm else 0.)
        if info or diagnostics["relative_residual"]>iteration["rtol"]:
            return dict(status="unresolved",reason="gmres",unknowns=size,**diagnostics)
    radiation = dict(front=0.,back=0.)
    collected = dict.fromkeys(apertures,0.)
    m = len(rows)
    gap_loss = np.zeros(m-1)
    guided = 0.
    if splits is not None:
        channels = np.zeros((len(bounds)-1,2,len(directions)))
    incident = 0.
    # Accumulate bare, interference and total independently.
    gaps = np.zeros((3,m-1))
    outputs = {k:np.zeros(3) for k in radiation}
    pupils = {k:np.zeros(3) for k in apertures}
    if volume is not None:
        spec,points = volume
        g = spec["gap"]
        fields = np.zeros((2,len(points),3),complex)

        def accumulate(index,solution):
            # Remove incoming traces before propagating the two outgoing
            # waves from opposite interfaces. The TM normal signs differ.
            forward = solution[:,g]-solution[:,2*m-1+g]
            backward = solution[:,g+1]-solution[:,m+g]
            kz = k0*q[g+1]
            a = forward*np.exp(1j*kz*(points[:,2:3]-positions[g]))
            b = backward*np.exp(1j*kz*(positions[g+1]-points[:,2:3]))
            phase = w*np.exp(1j*k0*rho*(points[:,:2]@directions.T))
            fields[index,:,:2] += (phase*(a+b))@d
            if tm:
                fields[index,:,2] += (rho/q[g+1])*np.sum(phase*(b-a),axis=1)

    def gap_power(e,h):
        left = (h[:,:m-1]-2*h[:,2*m-1:])*adm[1:-1]
        right = (2*h[:,m:2*m-1]-h[:,1:m])*adm[1:-1]
        return np.sum((e[:,:m-1].conj()*left-e[:,1:m].conj()*right).real,axis=0)

    for rho,w,f,response,adm,test,d,q,band,tm in samples(lossy or depth):
        sources = np.stack([f[:,ids]@current[ids] for ids in rows],axis=1)
        if test is not None:
            projected = np.stack([test[:,ids]@current[ids] for ids in rows],axis=1)
            excited = sources@response[:m].T
            guided += float(.5e-18*(w*np.vdot(projected,excited)).real)
            if splits is not None:
                channels[band,int(tm)] += .5e-18*(w*np.sum(projected.conj()*excited,axis=1)).real
            continue
        scattered = -sources@response.T
        scale = .5e-18*w
        if lossy:
            gap_loss += scale*gap_power(scattered,scattered)
        if beams:
            incoming,bare = background(rho,d,q,response,adm)
            total = bare+scattered
            if volume is not None:
                accumulate(0,bare)
                accumulate(1,scattered)
            if lossy:
                gaps[0] += scale*gap_power(bare,bare)
                gaps[1] += scale*(gap_power(bare,scattered)+gap_power(scattered,bare))
                gaps[2] += scale*gap_power(total,total)
        for side,i in (("front",0),("back",-1)):
            weight = scale*adm[i].real
            out = scattered[:,i if i==0 else m-1]
            power = float(weight*np.vdot(out,out).real)
            radiation[side] += power
            if beams:
                incident += float(weight*np.vdot(incoming[:,i],incoming[:,i]).real)
                empty = bare[:,i if i==0 else m-1]-incoming[:,i]
                parts = weight*np.array([np.vdot(empty,empty).real,2*np.vdot(empty,out).real,
                                         np.vdot(empty+out,empty+out).real])
                outputs[side] += parts
            if side in apertures and rho<apertures[side]:
                collected[side] += power
                if beams:
                    pupils[side] += parts
    if volume is not None:
        scale = .5*k0*1e-18*(media[g+1]**2).imag*np.prod(np.asarray(spec["pitch_nm"],float))/376.730313
        bg,sc = fields
        powers = dict(background=abs(bg)**2,scattered=abs(sc)**2,
                      cross=2*(bg.conj()*sc).real,total=abs(bg+sc)**2)
        diagnostics["gap_window"] = dict(spec=spec,**{
            key+"_W":(scale*val.sum(axis=1)).tolist() for key,val in powers.items()})
    if beams:
        diagnostics["incident_W"] = incident
        for j,name in enumerate(("background","cross","total")):
            diagnostics[name] = dict(gap_loss_W=gaps[j].tolist(),
                outgoing_W={k:float(v[j]) for k,v in outputs.items()},
                collected_W={k:float(v[j]) for k,v in pupils.items()})
    if splits is not None:
        diagnostics["guided_channels"] = [
            dict(interval=[float(lo),float(hi)],polarization=pol,power_W=float(values.sum()),
                 azimuth_W=values.tolist())
            for (lo,hi),pair in zip(zip(bounds,bounds[1:]),channels)
            for pol,values in zip(("TE","TM"),pair)]
    if poles is not None:
        diagnostics["slab_modes"] = poles
        for channel in diagnostics["guided_channels"]:
            lo,hi = channel["interval"]
            channel["orders"] = [p["order"] for p in poles if p["polarization"]==channel["polarization"]
                                 and lo<p["neff"][0] and p["neff"][1]<hi]
    if depth:
        diagnostics.update(guided_W=guided,contour_depth=depth)
    if lossy:
        diagnostics["gap_scattered_loss_W"] = gap_loss.tolist()
    return drive,current,radiation,collected,residual,diagnostics


class _Exhausted(Exception):
    pass


def solve(*,frame,wavelength_nm,n,sheets,waves=None,beams=None,radial_nodes,azimuth_nodes,evanescent_limit,
          max_unknowns=None,media_n=None,collection_na=None,iteration=None, gap_k=None, contour_depth=None,
          tail_panels=1,max_angular_samples=None,guided_splits=None,gap_window=None):
    """Compute edge currents, radiation into each half space and registered heat."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",package="numpy")
    axes = np.array(_basis(frame))
    if gap_window is not None and (not beams or gap_k is None):
        raise ValueError("local gap loss requires beams and lossy spacers")
    if bool(waves)==bool(beams):
        raise ValueError("choose plane waves or finite beams")
    if (not sheets or not all(_number(x) and x>0 for x in (wavelength_nm,n,evanescent_limit))
            or type(radial_nodes)!=int or radial_nodes<1 or type(azimuth_nodes)!=int
            or azimuth_nodes<4 or azimuth_nodes%2
            or max_unknowns is not None and (type(max_unknowns)!=int or max_unknowns<1)):
        raise ValueError("require sheets, illumination, positive scales and even azimuth sampling")
    edges,cells = _mesh(sheets)
    count = len(edges)
    if max_unknowns is not None and count>max_unknowns:
        return dict(status="unresolved",reason="max_unknowns",unknowns=count,max_unknowns=max_unknowns)
    layer,axis,jj,ii = np.array([e[:4] for e in edges]).T
    x,y,z,dx,dy = np.array([e[4:] for e in edges]).T
    k = 2*pi*n/wavelength_nm

    def basis(p):
        # Triangle along the current, constant transverse to it.
        sx = np.sinc(p[:,0,None]*dx*k/(2*pi))
        sy = np.sinc(p[:,1,None]*dy*k/(2*pi))
        return dx*dy*sx*sy*np.where(axis==0,sx,sy)*np.exp(-1j*k*(p@np.stack([x,y])))

    if iteration is not None and (set(iteration)!={"restart","cycles","rtol"}
            or any(type(iteration[k])!=int or iteration[k]<1 for k in ("restart","cycles"))
            or not _number(iteration["rtol"]) or not 0<iteration["rtol"]<1):
        raise ValueError("give positive restart and cycles with relative tolerance in (0,1)")
    if contour_depth is not None and (gap_k is not None or not _number(contour_depth)
                                      or contour_depth<=0):
        raise ValueError("give positive contour depth for transparent backgrounds only")
    if (type(tail_panels)!=int or tail_panels<1 or max_angular_samples is not None
            and (type(max_angular_samples)!=int or max_angular_samples<1)):
        raise ValueError("use positive integer panels and angular budget")
    usage = dict(angular_samples=0)
    def exhausted():
        return dict(status="unresolved",reason="max_angular_samples",unknowns=count,
                    max_angular_samples=max_angular_samples,**usage)
    if max_angular_samples is not None and (tail_panels+2)*radial_nodes*azimuth_nodes>max_angular_samples:
        return exhausted()
    layered = guided_splits is not None or bool(beams) or tail_panels>1 or contour_depth is not None or gap_k is not None or iteration is not None or media_n is not None or collection_na is not None
    media = np.asarray([n]*(len(sheets)+1) if media_n is None else media_n)
    if (len(media)!=len(sheets)+1 or not all(_number(v) and v>0 for v in
            ([n] if media_n is None else media_n)) or media[0]!=n
            or (gap_k is None and contour_depth is None and max(media)>max(media[0],media[-1]))):
        raise ValueError("require positive indices starting at n, no higher-index guiding layer")
    indices = media.tolist()
    if gap_k is not None:
        if len(gap_k)!=len(sheets)-1 or not all(_number(v) and v>0 for v in gap_k):
            raise ValueError("give positive extinction coefficients in all gaps")
        media = media+1j*np.array([0,*gap_k,0])
    pupils = {} if collection_na is None else collection_na
    if (not isinstance(pupils,dict) or set(pupils)-{"front","back"}
            or any(not _number(v) or not 0<=v<=indices[0 if side=="front" else -1]
                   for side,v in pupils.items())):
        raise ValueError("require front/back numerical aperture inside exterior light cone")
    drive = np.zeros(count,complex)
    for b in beams or []:
        if (set(b)!={"na","side","center_nm","radius_nm","E_uv_V_m"} or b["side"] not in ("front","back")
                or not _number(b["na"]) or not 0<b["na"]<=indices[0 if b["side"]=="front" else -1]
                or not _number(b["radius_nm"]) or b["radius_nm"]<=0 or len(b["center_nm"])!=3
                or not all(map(_number,b["center_nm"])) or len(b["E_uv_V_m"])!=2
                or not all(map(_pair,b["E_uv_V_m"]))):
            raise ValueError("give a finite Gaussian beam within its incident light cone")
    for wave in waves or []:
        p,e = wave["k_uv"],wave["E_uv_V_m"]
        if (set(wave)!={"k_uv","E_uv_V_m","side"} or wave["side"] not in ("front","back")
                or not _pair(p) or sum(a*a for a in p)>=1 or len(e)!=2 or not all(map(_pair,e))):
            raise ValueError("supply propagating waves referenced to frame.origin_nm")
        if layered:
            continue
        q = np.sqrt(1-sum(a*a for a in p))*(1 if wave["side"]=="front" else -1)
        drive += basis(np.array([p]))[0].conj()*np.exp(1j*k*q*z)*np.array([complex(*a) for a in e])[axis]

    operator = np.zeros((count,count),complex) if iteration is None else None
    blocks = []
    for _,_,_,ids,scale in cells:
        a = axis[ids]
        block = scale*((a[:,None]==a).astype(int)+np.eye(len(a)))
        if operator is not None:
            operator[np.ix_(ids,ids)] += block
        blocks.append(block)

    roots,weights = np.polynomial.legendre.leggauss(radial_nodes)
    phi = np.arange(azimuth_nodes)*2*pi/azimuth_nodes
    directions = np.stack([np.cos(phi),np.sin(phi)],axis=1)
    extra = {}
    if layered:
        positions = np.array([s["offset_nm"][2] for s in sheets])
        volume = None if gap_window is None else (gap_window,_volume(np,gap_window,positions))
        try:
            answer = _layered(
                np,media,positions,k/n,layer,axis,basis,waves or [],operator,roots,weights,
                directions,evanescent_limit,pupils,iteration,cells,blocks,contour_depth,
                tail_panels,usage,max_angular_samples,beams,guided_splits,volume)
        except _Exhausted:
            return exhausted()
        if isinstance(answer,dict):
            return dict(answer,**usage)
        drive,current,radiation,collected,residual,diagnostics = answer
        extra = dict(**diagnostics,media_n=indices,collection_na=pupils,collected_W=collected)
        if volume is not None:
            spec,points = volume
            window = extra["gap_window"]
            watts = np.asarray(window["total_W"])*spec["heat_fraction"]
            window["heat"] = dict(frame="bench",source=spec["source"],
                points_m=((frame["origin_nm"]+points@axes)*1e-9).tolist(),
                cell_edges_m=(axes*np.asarray(spec["pitch_nm"])[:,None]*1e-9).tolist(),
                power_W=watts.tolist(),total_W=float(watts.sum()))
        if gap_k is not None:
            extra["gap_k"] = list(gap_k)
    else:
        usage["angular_samples"] = 3*azimuth_nodes*radial_nodes
        scale = (376.730313/n)/2*(k/(2*pi))**2*(2*pi/azimuth_nodes)
        groups = [np.flatnonzero(axis==a) for a in range(2)]
        def samples(limit,near):
            for t,w in zip((roots+1)*limit/2,weights*limit/2):
                q = 1j*t if near else t
                p = directions*np.sqrt(1-(q*q).real)
                yield q,p,basis(p),scale*w*(-1j if near else 1)

        distance = abs(z[:,None]-z)
        for limit,near in ((1,False),(evanescent_limit,True)):
            for q,p,f,w in samples(limit,near):
                phase = np.exp(1j*k*q*distance)
                for a,ia in enumerate(groups):
                    for b,ib in enumerate(groups):
                        proj = (a==b)-p[:,a]*p[:,b]
                        idx = np.ix_(ia,ib)
                        operator[idx] += w*phase[idx]*(f[:,ia].conj().T@(proj[:,None]*f[:,ib]))
        current = np.linalg.solve(operator,drive)
        residual = operator@current-drive
        # Independently integrate the two outgoing spectra, including interference.
        radiation = dict(front=0.,back=0.)
        for q,p,f,w in samples(1,False):
            for side,sign in (("front",1),("back",-1)):
                spectrum = f*(current*np.exp(sign*1j*k*q*z))
                vector = np.stack([spectrum[:,ids].sum(axis=1) for ids in groups],axis=1)
                radiation[side] += float(.25e-18*w*((abs(vector)**2).sum()-(
                    abs((vector*p).sum(axis=1))**2).sum()))
    results = []
    for l,s in enumerate(sheets):
        du,dv = s["pitch_nm"]
        ids = np.flatnonzero(layer==l)
        amps = current[ids]
        results.append(dict(source=s["source"],kind=s["kind"],offset_nm=s["offset_nm"],
            pitch_nm=s["pitch_nm"],missing_axes=sorted({0,1}-set(axis[ids])),
            edge_axis_ji=np.stack([axis,jj,ii],axis=1)[ids].tolist(),
            current_A_m=np.stack([amps.real,amps.imag],axis=1).tolist(),
            cell_absorbed_W=[[0.]*len(row) for row in s["impedance_ohm"]],
            heat=dict(frame="bench",source=s["source"],points_m=[],power_W=[],
                      cell_edges_m=(axes[:2]*np.array([[du],[dv]])*1e-9).tolist())))
    for (l,j,i,ids,_),block in zip(cells,blocks):
        a = current[ids]
        loss = float(.5e-18*np.vdot(a,block.real@a).real)
        results[l]["cell_absorbed_W"][j][i] = loss
        h = results[l]["heat"]
        s = sheets[l]
        du,dv = s["pitch_nm"]
        center = np.array(s["offset_nm"])+[(i+.5)*du,(j+.5)*dv,0]
        h["points_m"].append(((frame["origin_nm"]+center@axes)*1e-9).tolist())
        h["power_W"].append(loss*s["heat_fraction"])
    for r in results:
        r["absorbed_W"] = sum(map(sum,r["cell_absorbed_W"]))
        r["heat"]["total_W"] = sum(r["heat"]["power_W"])
    absorbed = sum(r["absorbed_W"] for r in results)
    if beams:
        total = extra["total"]
        extra["total_balance_W"] = (extra["incident_W"]-absorbed-sum(total["outgoing_W"].values())
                                    -sum(total["gap_loss_W"])-extra.get("guided_W",0.))
    scattered = sum(radiation.values())
    extracted = float(.5e-18*np.vdot(current,drive).real)
    return dict(status="computed",**extra,**usage,unknowns=count,frame=frame,n=n,wavelength_nm=wavelength_nm,
                sheets=results,absorbed_W=absorbed,scattered_W=scattered,outgoing_W=radiation,
                extracted_W=extracted,balance_W=extracted-absorbed-scattered-extra.get("guided_W",0.)-sum(extra.get("gap_scattered_loss_W",[])),
                residual_V_m=float(np.linalg.norm(residual/(dx*dy))))


def extend(*,request,max_total_samples,max_extensions,tolerance_W,consecutive=2):
    """Double the evanescent tail at fixed panel width under one angular budget."""
    from math import hypot,sqrt,fsum
    if (any(type(x)!=int or x<1 for x in (max_total_samples,max_extensions,consecutive))
            or not _number(tolerance_W) or tolerance_W<0):
        raise ValueError("give positive sample, extension and streak limits and nonnegative watts")
    case = dict(request)
    if case.get("media_n") is None:
        case["media_n"] = [case["n"]]*(len(case["sheets"])+1)
    history = []
    report = dict(history=history,angular_samples=0,max_total_samples=max_total_samples,
                  max_extensions=max_extensions,tolerance_W=tolerance_W,consecutive=consecutive)
    previous = None
    streak = 0
    for step in range(max_extensions+1):
        remaining = max_total_samples-report["angular_samples"]
        if not remaining:
            return dict(report,status="unresolved",reason="max_total_samples")
        cap = request.get("max_angular_samples")
        case["max_angular_samples"] = remaining if cap is None else min(cap,remaining)
        result = solve(**case)
        used = result.get("angular_samples",0)
        report["angular_samples"] += used
        row = dict(evanescent_limit=case["evanescent_limit"],tail_panels=case.get("tail_panels",1),
                   angular_samples=used,status=result["status"])
        history.append(row)
        if result["status"]!="computed":
            reason = result.get("reason")
            if reason=="max_angular_samples" and (cap is None or remaining<=cap):
                reason = "max_total_samples"
            return dict(report,status=result["status"],reason=reason,attempt=result)
        def powers(data):
            for sheet in data["sheets"]:
                for line in sheet["cell_absorbed_W"]:
                    yield from line
            for key in ("outgoing_W","collected_W"):
                yield from data[key].values()
            yield from data.get("gap_scattered_loss_W",[])
            if "gap_window" in data:
                for key in ("background_W","scattered_W","cross_W","total_W"):
                    yield from data["gap_window"][key]
            yield data.get("guided_W",0.)
            for channel in data.get("guided_channels",[]):
                yield from channel["azimuth_W"]
            if "total" in data:
                for key in ("total","cross","background"):
                    yield from data[key]["gap_loss_W"]
                    yield from data[key]["outgoing_W"].values()
                    yield from data[key]["collected_W"].values()
        now = list(powers(result))
        row.update(absorbed_W=result["absorbed_W"],balance_W=result["balance_W"])
        if previous is not None:
            change = fsum(abs(x-y) for x,y in zip(previous,now))
            streak = streak+1 if change<=tolerance_W else 0
            row.update(change_l1_W=change,streak=streak)
            if streak>=consecutive:
                return dict(report,status="within_tolerance",fine=result)
        previous = now
        # Stable form of sqrt((1+2*(hypot(1,L)-1))**2-1).
        limit = case["evanescent_limit"]
        h = hypot(1,limit)
        case.update(tail_panels=2*row["tail_panels"],evanescent_limit=2*limit*sqrt(h/(h+1)))
    return dict(report,status="unresolved",reason="max_extensions")


def refine(*,request,factor,quadrature,tolerance_W):
    """Compare mesh, cutoff and angular integration on each original footprint."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",package="numpy")
    keys = {"radial_nodes","azimuth_nodes","evanescent_limit"}
    if (type(factor)!=int or factor<2 or not _number(tolerance_W) or tolerance_W<0
            or set(quadrature)!=keys or any(quadrature[k]<=request[k] for k in keys)):
        raise ValueError("increase quadrature and cutoff, subdivide by >=2, give nonnegative watts")
    def split(s):
        return dict(s,pitch_nm=[d/factor for d in s["pitch_nm"]],
                    impedance_ohm=[[z for z in row for _ in range(factor)]
                                   for row in s["impedance_ohm"] for _ in range(factor)])
    fine = dict(request,**quadrature,sheets=[split(s) for s in request["sheets"]])
    previous = None
    changes = {}
    for name,case in (("base",request),
                      ("quadrature",dict(request,**dict(quadrature,evanescent_limit=request["evanescent_limit"]))),
                      ("cutoff",dict(request,**quadrature)),("mesh",fine)):
        result = solve(**case)
        if result["status"]!="computed":
            return dict(result,stage=name,changes=changes)
        if previous:
            differences = []
            for old,new in zip(previous["sheets"],result["sheets"]):
                loss = np.asarray(new["cell_absorbed_W"])
                if name=="mesh":
                    ny,nx = np.shape(old["cell_absorbed_W"])
                    loss = loss.reshape(ny,factor,nx,factor).sum(axis=(1,3))
                differences.append(float(abs(loss-old["cell_absorbed_W"]).sum()))
            changes[name] = dict(sheet_l1_W=differences,cell_l1_W=sum(differences),
                                 extracted_W=result["extracted_W"]-previous["extracted_W"],
                                 **{side+"_W":p-previous["outgoing_W"][side]
                                    for side,p in result["outgoing_W"].items()})
            if "total" in result:
                for key in ("incident_W","total_balance_W"):
                    changes[name][key] = result[key]-previous[key]
                for kind in ("total","cross","background"):
                    for key,values in result[kind].items():
                        prior = previous[kind][key]
                        change = (sum(abs(v-prior[k]) for k,v in values.items()) if isinstance(values,dict)
                                  else sum(abs(v-u) for v,u in zip(values,prior)))
                        changes[name][kind+"_"+key] = change
            if "gap_window" in result:
                for k in ("background_W","scattered_W","cross_W","total_W"):
                    changes[name]["window_"+k] = sum(abs(a-b) for a,b in zip(
                        result["gap_window"][k],previous["gap_window"][k]))
            if "guided_channels" in result:
                changes[name]["guided_l1_W"] = sum(abs(a["power_W"]-b["power_W"])
                    for a,b in zip(result["guided_channels"],previous["guided_channels"]))
            if "guided_W" in result:
                changes[name]["guided_W"] = result["guided_W"]-previous["guided_W"]
            if "gap_scattered_loss_W" in result:
                changes[name]["gap_l1_W"] = sum(abs(a-b) for a,b in zip(
                    result["gap_scattered_loss_W"],previous["gap_scattered_loss_W"]))
            for side,p in result.get("collected_W",{}).items():
                changes[name]["collected_"+side+"_W"] = p-previous["collected_W"][side]
        previous = result
    ok = all(abs(value)<=tolerance_W for item in changes.values()
             for key,value in item.items() if key!="sheet_l1_W")
    if not ok:
        if "gap_window" in result:
            result["gap_window"]["heat"] = None
        for sheet in result["sheets"]:
            sheet["heat"] = None
    return dict(status="within_tolerance" if ok else "unresolved",fine=result,changes=changes,
                tolerance_W=tolerance_W,factor=factor,quadrature=quadrature)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
