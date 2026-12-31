"""Open Yee lattice, finite tensor voxels and an infinite stratified support."""
import json
import math
import sys

from . import open3d, yee3d, yee_current as current, yee_modes, yee_remote, yee_layers
from .yee3d import EPS, MU, C


def _waves(t, rho2, layers):
    """Tangential E reflection, referenced to the first tangential node."""
    return yee_layers.waves(t,rho2,layers)[:3]


def _basis(x,y,p,t):
    import numpy as np
    rho = np.sqrt(x*x+y*y)
    u,v = x/rho,y/rho
    s = np.column_stack((-v,u,0*v))
    d = np.column_stack((u*p,v*p,-rho))/t
    return s,d


def _amplitude(q, basis, keys, z):
    import numpy as np
    xyz,axes = map(np.array,zip(*keys))
    positions = xyz/2
    positions[:,2] -= z
    return np.exp(-1j*(q@positions.T))*basis[:,axes]


def _background(t, nodes, layers, z):
    import numpy as np
    # Integrate the reflected part on the deformed Brillouin torus.
    a = np.pi*(np.arange(2*nodes)+.5)/nodes-np.pi
    q = a-.42j*np.sin(a)
    w = (1-.42j*np.cos(a))/(2*nodes)
    x,y = (v.ravel() for v in np.meshgrid(q,q))
    px,py = 2*np.sin(x/2),2*np.sin(y/2)
    p,v,r,pb,vb,trans,_,_ = yee_layers.waves(t,px**2+py**2,layers)
    weights = np.outer(w,w).ravel()*1j*t*t/(2*np.sin(v))
    inc = np.column_stack((x,y,v))
    # Reverse normal coordinate in the output TM polarization.
    receive = inc*[-1,-1,1]
    basis = _basis(px,py,p,t)
    green = yee_remote._kernel(t,nodes)

    def link(source,target,columns):
        result = yee_remote._operator(t,green,source,target)(columns)
        keys = list(target)
        for b,reflection in zip(basis,r):
            incoming = _amplitude(inc,b,source,z)@columns
            reflected = (weights*reflection)[:,None]*incoming
            for i in range(0,len(keys),64):
                out = _amplitude(receive,b*[1,1,-1],keys[i:i+64],z)
                result[i:i+64] += out.T@reflected
        return result
    end = z+sum(row["cells"] for row in layers[:-1])
    def substrate(source,target,columns):
        output = np.zeros((len(target),columns.shape[1]),complex)
        keys = list(target)
        for j,b in enumerate(basis):
            incoming = _amplitude(inc,b,source,z)@columns
            transmitted = (weights*trans[j])[:,None]*incoming
            # Transmission is referenced to tangential E. Reconstruct
            # the longitudinal substrate component by transversality.
            out_basis = b.copy()
            if j:
                out_basis[:,2] *= p/pb
            for i in range(0,len(keys),64):
                out = _amplitude(-np.column_stack((x,y,vb)),out_basis,keys[i:i+64],end)
                output[i:i+64] += out.T@transmitted
        return output
    link.substrate = substrate
    return link


def _radiation(t,dx,center,nodes,layers,z,keys,columns,passive,depths):
    """Real-axis propagating and supercritical substrate channels."""
    import numpy as np
    a,w = np.polynomial.legendre.leggauss(nodes)
    phi = 2*np.pi*np.arange(2*nodes)/(2*nodes)
    scale = 2*center/(MU*C)*dx**2*t**3/(8*np.pi*nodes)
    top,bottom,high = np.zeros((3,columns.shape[1]))
    # Integrate in p_z or Im(p_z), splitting at every critical circle.
    eps = [yee_layers.permittivity(row) for row in layers]
    lossy = any(e.imag for e in eps)
    heat = np.zeros((len(layers)-1,columns.shape[1]))
    # Evaluate the full-plane flux at each Yee window centre as well as
    # the requested depth boundaries. Keep both distinct from window flux.
    flux = np.zeros((len(depths)+24 if depths else 0,columns.shape[1]))
    def deposit(qb,power):
        if depths:
            for i,d in enumerate([*depths,*(i+.5 for i in range(24))]):
                flux[i] += np.exp(-2*d*qb.imag)@power
    cuts = sorted({0.,*(t*math.sqrt(e.real-1) for e in eps)})
    end = 1.92
    if lossy:
        cuts.append(math.sqrt(end**2-t*t))
    else:
        cuts = [h for h in cuts if h<=t*math.sqrt(eps[-1].real-1)]
    modes = yee_layers.poles(t=t,layers=layers) if passive and not depths else []
    modal = np.zeros((len(modes),columns.shape[1]))
    for lo,hi in [(-t,0.),*zip(cuts,cuts[1:])]:
        theta = (a+1)*np.pi/4
        h = lo+(hi-lo)*np.sin(theta)**2
        dh = (hi-lo)*np.sin(2*theta)*np.pi/4*w
        rho = np.sqrt(t*t+np.sign(lo or 1)*h*h)
        radial = rho[:,None]*np.exp(1j*phi)
        x,y = radial.real.ravel(),radial.imag.ravel()
        p,q,r,_,qb,_,trans,loss = yee_layers.waves(t,np.repeat(rho**2,len(phi)),layers)
        k = np.column_stack((2*np.arcsin(x/2),2*np.arcsin(y/2),q))
        jac = scale*np.repeat(dh,len(phi))/np.cos(k/2).prod(axis=1).real
        for j,b in enumerate(_basis(x,y,p,t)):
            forward = _amplitude(k,b,keys,z)@columns
            if passive:
                intensity = abs(forward)**2
                for m,part in enumerate(loss):
                    heat[m] += (.5*jac*part[j])@intensity
                if depths:
                    deposit(qb,(.5*jac*trans[j])[:,None]*intensity)
                if lo<0:
                    bottom += (.5*jac*trans[j])@intensity
                else:
                    high += (.5*jac*trans[j])@intensity
            if lo<0:
                reverse = _amplitude(k*[1,1,-1],b*[1,1,-1],keys,z)@columns
                top += .5*jac@abs(reverse+r[j,:,None]*forward)**2
                if not passive:
                    bottom += .5*(jac*(1-abs(r[j])**2))@abs(forward)**2
            elif not passive:
                # For imaginary p_z the reflected TM dyad is minus an
                # outer product with its conjugate. Only Im(r) does work.
                high += (jac*(-1)**j*r[j].imag)@abs(forward)**2
    for m,row in enumerate(modes):
        radial = row["rho"]*np.exp(1j*phi)
        x,y = radial.real,radial.imag
        h = row["h"]
        k = np.column_stack((2*np.arcsin(x/2),2*np.arcsin(y/2),
                             np.full(len(phi),2j*np.arcsinh(h/2))))
        jac = scale*np.pi*abs(row["residue"])/np.cos(k/2).prod(axis=1).real
        b = _basis(x,y,1j*h,t)[row["polarization"]=="TM"]
        modal[m] = jac@abs(_amplitude(k,b,keys,z)@columns)**2
    if lossy:
        # Beyond the circular part integrate the four corners and sides
        # in lattice phase coordinates. No radial Jacobian singularity.
        cut = 2*np.arcsin(end/2)
        for lo,hi in ((0.,cut),(cut,np.pi)):
            u = hi-(hi-lo)*((a+1)/2)**2
            du = w*(hi-lo)*(a+1)/2
            start = 2*np.arcsin(np.sqrt(np.maximum(0,end**2/4-np.sin(u/2)**2)))
            v = start[:,None]+(np.pi-start[:,None])*(a+1)/2
            dv = (np.pi-start[:,None])*w/2
            for sx,sy in ((1,1),(-1,1),(1,-1),(-1,-1)):
                ux,vy = np.repeat(sx*u,nodes),sy*v.ravel()
                x,y = 2*np.sin(ux/2),2*np.sin(vy/2)
                p,q,_,_,qb,_,trans,loss = yee_layers.waves(t,x*x+y*y,layers)
                k = np.column_stack((ux,vy,q))
                jac = scale*nodes/np.pi*(du[:,None]*dv).ravel()/np.sin(q).imag
                for j,b in enumerate(_basis(x,y,p,t)):
                    intensity = abs(_amplitude(k,b,keys,z)@columns)**2
                    if depths:
                        power = (.5*jac*trans[j])[:,None]*intensity
                        high += power.sum(axis=0)
                        deposit(qb,power)
                    for m,part in enumerate(loss):
                        heat[m] += (.5*jac*part[j])@intensity
    return top,bottom,high,heat,modes,modal,flux


def project(*,window,pitch_nm,ports,rtol=1e-10):
    """Joint signed-flux projection with dependent template detection."""
    import numpy as np
    if not 0<rtol<1 or not ports or not 0<pitch_nm<math.inf:
        raise ValueError("give named ports, positive pitch and rank tolerance in (0,1)")
    def field(data):
        e,h = (yee_modes._complex(data[k]) for k in ("E_V_s_m","H_A_s_m"))
        if e.shape!=h.shape or e.shape!=(2,*window["shape"]):
            raise ValueError("use matching tangential port fields")
        return np.stack((e.ravel(),(MU*C*np.stack((h[1],-h[0]))).ravel()))
    def flux(a,b):
        return (np.vdot(a[0],b[1])+np.vdot(a[1],b[0]))*(pitch_nm*1e-9)**2/(MU*C)
    templates = np.array([field(p) for p in ports.values()])
    norm = np.linalg.norm(templates,axis=(1,2))
    if np.any(norm==0):
        raise ValueError("zero template")
    data = templates/norm[:,None,None]
    u,s,vh = np.linalg.svd(data.reshape(len(data),-1).T,full_matrices=False)
    rank = int((s>s[0]*rtol).sum())
    basis = u[:,:rank].T.reshape(rank,*templates.shape[1:])
    gram = np.array([[flux(a,b) for b in basis] for a in basis])
    ev = np.linalg.eigvalsh(gram)
    out = dict(names=list(ports),rank=rank,rtol=rtol,
               metric_eigenvalues=(ev*(MU*C)/(pitch_nm*1e-9)**2).tolist())
    if min(abs(np.asarray(out["metric_eigenvalues"])))<=rtol:
        return dict(out,status="unresolved")
    for label in ("signal","reference"):
        f = field(window[label])
        c = np.linalg.solve(gram,[flux(a,f) for a in basis])
        coeff = (vh[:rank].conj().T@(c/s[:rank]))/norm
        fit = np.einsum("i,ijk->jk",coeff,templates)
        res = f-fit
        out[label] = dict(coefficients=current._pairs(coeff),
                          projected_J_Hz=float(flux(fit,fit).real),
                          complement_J_Hz=float(flux(res,res).real),
                          cross_J_Hz=float(2*flux(fit,res).real))
    return dict(out,status="computed")


def leads(*,window,pitch_nm,ports,segments,direction,rtol=1e-10):
    """Launch into matched independent external guide modes without back-action."""
    import numpy as np
    if (direction not in (-1,1) or type(direction)!=int or not ports
            or not isinstance(segments,dict) or set(segments)!=set(ports)):
        raise ValueError("give one lead per port and an outward sign")
    area = (pitch_nm*1e-9)**2
    norms = []
    fields = []
    factors = []
    for name,port in ports.items():
        row = segments[name]
        beta = complex(*row["beta_nm_inv"])
        length = row["length_nm"]
        if not (0<=length<math.inf and 0<=beta.real<math.inf and 0<=beta.imag<math.inf
                and math.isfinite(abs(beta*length))):
            raise ValueError("expected finite length and passive propagation constant")
        factors.append(np.exp(1j*beta*length))
        e,h = (yee_modes._complex(port[k]) for k in ("E_V_s_m","H_A_s_m"))
        if e.shape!=h.shape or e.shape!=(2,*window["shape"]):
            raise ValueError("lead field must match window")
        norm = direction*2*area*yee_remote._cross(e,h).real
        if not norm>0:
            raise ValueError("expected outward template flux")
        fields.append((e,h))
        norms.append(math.sqrt(norm))
    gram = np.array([[direction*area*(yee_remote._cross(a,d)+yee_remote._cross(c,b).conjugate())
                      for c,d in fields] for a,b in fields])/np.outer(norms,norms)
    joint = project(window=window,pitch_nm=pitch_nm,ports=ports,rtol=rtol)
    defect = float(np.linalg.norm(gram-np.eye(len(ports)),ord=2))
    if defect>rtol or joint["status"]!="computed" or joint["rank"]!=len(ports):
        return dict(status="unresolved",orthogonality_defect=defect,projection=joint)
    out = dict(status="computed",orthogonality_defect=defect,names=list(ports),
               direction=direction,segments=segments,projection=joint)
    for label in ("reference","signal"):
        row = joint[label]
        a = yee_modes._complex(row["coefficients"])*norms
        b = a*factors
        out[label] = dict(input_sqrt_J_Hz=current._pairs(a),output_sqrt_J_Hz=current._pairs(b),
                          delivered_J_Hz=(abs(b)**2).tolist(),
                          attenuation_J_Hz=(abs(a)**2-abs(b)**2).tolist(),
                          projection_difference_J_Hz=direction*row["projected_J_Hz"]-sum(abs(a)**2))
    return out


def prepare(**case):
    """Solve all drive columns with one material matrix and return a window reader."""
    return _prepare(False, **case)


def _prepare(freeze, *,source,shape,pitch_nm,courant,steps,cells,excitations,valid_nm,wavelength_nm,
            interface,layers,nodes=32,support="monotone",depths_cells=None):
    if open3d.np is None:
        return dict(status="missing_dependency",package="numpy"),None
    import numpy as np
    if (type(nodes)!=int or not 12<=nodes<=96 or not isinstance(source,str) or not source.strip()
            or type(steps)!=int or steps<1 or not isinstance(excitations,dict) or not excitations
            or any(not d or not isinstance(k,str) or not k for k,d in excitations.items())
            or len(shape)!=3 or any(type(n)!=int or not 2<=n<=2**31 for n in shape)
            or not 0<courant<1/math.sqrt(3) or not 0<pitch_nm<math.inf
            or len(valid_nm)!=2 or not 0<valid_nm[0]<=valid_nm[1]<math.inf
            or type(interface)!=int or not 1<=interface<=2**31 or not layers):
        raise ValueError("invalid stratified lattice study")
    if support not in ("monotone","passive","absorbing"):
        raise ValueError("expected monotone, passive or absorbing support")
    absorbing = support=="absorbing"
    if absorbing:
        if (not isinstance(depths_cells,(list,tuple)) or not depths_cells
                or any(type(d) not in (int,float) or not 0<d<math.inf for d in depths_cells)
                or any(a>=b for a,b in zip(depths_cells,depths_cells[1:]))):
            raise ValueError("supply increasing positive depths_cells in the absorbing substrate")
    elif depths_cells is not None:
        raise ValueError("depths_cells requires absorbing support")
    epsilon = yee_layers.check(layers,absorbing=absorbing)
    previous = 1
    for j,layer in enumerate(layers if support=="monotone" else []):
        if (set(layer)!=({"epsilon_r","cells"} if j<len(layers)-1 else {"epsilon_r"})
                or type(layer["epsilon_r"]) not in (int,float) or not previous<=layer["epsilon_r"]<math.inf
                or type(layer.get("cells",1))!=int or not 1<=layer.get("cells",1)<=2**31):
            raise ValueError("use nondecreasing real permittivities and a final half-space")
        previous = layer["epsilon_r"]
    drives = [d for col in excitations.values() for d in col]
    material,_,dt = current._inputs(shape,steps,drives,"dense",1e-10,1,[],cells,courant,pitch_nm)
    yee3d._windows([wavelength_nm],None,steps,dt)
    dx = pitch_nm*1e-9
    angle = math.pi*C*dt/(wavelength_nm*1e-9)
    omega = 2*np.sin(angle)/dt
    center = np.cos(angle)
    t = omega*dx/C
    z = interface-.5
    summary = dict(source=source,pitch_nm=pitch_nm,wavelength_nm=wavelength_nm,dt_s=dt,
                   time_origin="pulse_start",phase="exp(-iwt)",unit="J/Hz",nodes=nodes,
                   interface=interface,layers=layers,grid_refinement_verified=False)
    if absorbing:
        summary.update(depths_cells=list(depths_cells))
    if support!="monotone":
        summary.update(support=support,substrate_index=interface+sum(l["cells"] for l in layers[:-1]))
    if not valid_nm[0]<=wavelength_nm<=valid_nm[1]:
        return dict(summary,status="outside_common_band"),None
    if not .15<=t<=1 or t*math.sqrt(epsilon)>=1.9:
        return dict(summary,status="outside_lattice_band"),None
    if any(g==0 and abs(w-omega/center)<=1e-14*w for _,_,w,g,_ in material.poles):
        return dict(summary,status="singular"),None

    keys = dict(material.edges)
    def key(d):
        return current._key(d["ijk"],"xyz".index(d["axis"]))
    for d in drives:
        keys.setdefault(key(d),len(keys))
    xyz,axes = map(np.array,zip(*keys))
    _check(xyz,z,xyz)
    weights = dt*np.exp(2j*angle*(np.arange(steps)+.5))
    direct = np.zeros((len(keys),len(excitations)),complex)
    for i,col in enumerate(excitations.values()):
        for d in col:
            direct[keys[key(d)],i] += 1j*(weights@d["J_A_m2"])/(EPS*omega)
    n = len(material.edges)
    link = _background(t,nodes,layers,z)
    raw = link(keys,keys,np.column_stack((np.eye(len(keys),n),direct)))
    kernel,blank = raw[:,:n],raw[:,n:]
    total,joint = blank.copy(),direct.copy()
    residual = np.zeros(len(excitations))
    if n:
        chi = material.chi+1j*center/(EPS*omega)*material.sigma
        freq = omega/center
        for _,ids,w,g,strength in material.poles:
            chi[ids,ids] += strength*w*w/(4*(w*w-freq**2-1j*g*freq))
        left = np.eye(n)-kernel[:n]@chi
        fields = np.linalg.solve(left,blank[:n])
        moment = chi@fields
        total += kernel@moment
        joint[:n] += moment
        residual = np.linalg.norm(fields-total[:n],axis=0)/np.where(
            np.linalg.norm(blank[:n],axis=0)>0,np.linalg.norm(blank[:n],axis=0),1.)
    if freeze:
        state = dict(keys=list(keys), names=list(excitations), t=float(t), center=float(center),
                     direct=current._pairs(direct), joint=current._pairs(joint),
                     total=current._pairs(total), material_edges=n, residual=residual.tolist())
        return summary,state
    return _output(summary,keys,direct,joint,total,t,center,link,cells,drives,
                   list(excitations),n,residual)


def _check(xyz,z,points):
    import numpy as np
    if (np.max(points[:,2])>=2*z or np.min(points[:,2])<2*z-48
            or np.ptp(np.vstack((xyz[:,:2],points[:,:2])),axis=0).max()>48):
        raise ValueError("keep edges strictly before support, within 24 pitches of it and 24 laterally")


def _output(summary,keys,direct,joint,total,t,center,link,cells,drives,excitations,n,residual):
    import numpy as np
    nodes, layers, interface = (summary[k] for k in ("nodes","layers","interface"))
    pitch_nm = summary["pitch_nm"]
    dx, z = pitch_nm*1e-9, interface-.5
    xyz = np.array([p for p,axis in keys])
    passive = summary.get("support") in ("passive","absorbing")
    depths = summary.get("depths_cells",[])
    top,bottom,high,loss,modes,modal,flux = _radiation(t,dx,center,nodes,layers,z,keys,joint,passive,depths)
    if passive:
        summary["guided_modes"] = modes
    factor = 2*center/(MU*C)*dx**2*t
    work = factor*(direct.conj()*total).sum(axis=0).imag
    heat = factor*(total.conj()*(joint-direct)).sum(axis=0).imag
    report = {}
    for i,name in enumerate(excitations):
        report[name] = dict(relative_residual=None if residual is None else residual[i],source_J_Hz=work[i],voxel_heat_J_Hz=heat[i],
            vacuum_J_Hz=top[i],substrate_cone_J_Hz=bottom[i],substrate_supercritical_J_Hz=high[i],
            balance_J_Hz=work[i]-heat[i]-top[i]-bottom[i]-high[i])
        if passive:
            report[name].update(layer_heat_J_Hz=loss[:,i].tolist(),guided_J_Hz=modal[:,i].sum(),
                                modal_J_Hz=modal[:,i].tolist())
            report[name]["balance_J_Hz"] -= loss[:,i].sum()+modal[:,i].sum()
        if depths:
            levels = flux[:len(depths),i]
            report[name].update(depth_flux_J_Hz=levels.tolist(),
                                depth_heat_J_Hz=(-np.diff([bottom[i]+high[i],*levels])).tolist(),
                                tail_heat_J_Hz=levels[-1])
    summary.update(status="computed",material_edges=n,all_edges=len(keys),energy=report)
    json.dumps(summary,allow_nan=False)
    occupied = {tuple(c["ijk"]) for c in cells}
    driven = {current._key(d["ijk"],"xyz".index(d["axis"])) for d in drives}

    def read(*,index,first,shape,ports=None,segments=None):
        substrate = passive and type(index)==int and 0<=index-summary["substrate_index"]<24
        if (type(index)!=int or len(first)!=2 or len(shape)!=2
                or any(type(n)!=int or not 1<=n<=24 for n in shape)
                or any(type(n)!=int for n in first) or not (substrate or interface-24<=index<interface-1)):
            raise ValueError("give an exterior z window with integer origin and positive dimensions")
        points,target = [],{}
        for i in range(first[0],first[0]+shape[0]):
            for j in range(first[1],first[1]+shape[1]):
                if (i,j,index) in occupied:
                    raise ValueError("place window in vacuum")
                for k in open3d._edges([i,j,index]):
                    if k in driven:
                        raise ValueError("window touches impressed current")
                    points.append(target.setdefault(k,len(target)))
        points2 = np.array([k[0] for k in target])
        if substrate:
            if np.ptp(np.vstack((xyz[:,:2],points2[:,:2])),axis=0).max()>48:
                raise ValueError("keep transverse span within 24 pitches")
        else:
            _check(xyz,z,points2)
        data = (link.substrate if substrate else link)(keys,target,np.column_stack((direct,joint)))
        windows = {}
        for i,name in enumerate(excitations):
            window = dict(axis="z",index=index,first=list(first),shape=list(shape),basis=["x","y"])
            for label,column in (("reference",i),("signal",i+len(excitations))):
                e,zh = open3d._center(data[points,column],t)
                def pack(f):
                    return current._pairs(f[:,:2].T.reshape(2,*shape))
                window[label] = dict(E_V_s_m=pack(center*e),H_A_s_m=pack(zh/(MU*C)))
            receiver = yee_remote.receive(window=window,pitch_nm=pitch_nm,ports={})
            if segments is not None:
                receiver["leads"] = leads(window=window,pitch_nm=pitch_nm,ports=ports,
                                          segments=segments,direction=1 if substrate else -1)
            elif ports:
                receiver["joint"] = project(window=window,pitch_nm=pitch_nm,ports=ports)
            if substrate and depths:
                depth = index-summary["substrate_index"]
                plane = flux[len(depths)+depth,i]
                receiver.update(depth_cells=depth+.5,plane_J_Hz=plane,
                                plane_minus_outward_window_J_Hz=plane-receiver["signal"]["signed_J_Hz"])
            elif substrate:
                receiver["substrate_minus_outward_window_J_Hz"] = bottom[i]+high[i]-receiver["signal"]["signed_J_Hz"]
            if 2*index+1<min(xyz[:,2]):
                receiver["vacuum_minus_outward_window_J_Hz"] = top[i]+receiver["signal"]["signed_J_Hz"]
            windows[name] = dict(window,receiver=receiver)
        json.dumps(windows,allow_nan=False)
        return windows
    return summary,read


def _digest(data):
    from hashlib import sha256
    return sha256(json.dumps(data,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()


def freeze(**case):
    """Save a self-contained complex response basis for a fixed device and frequency."""
    from .study import engine
    case = json.loads(json.dumps(case,allow_nan=False))
    summary,state = _prepare(True,**case)
    if state is None:
        return summary
    payload = dict(format="yee-stack/1",summary=summary,state=state,case=case,engine=engine())
    return dict(status="computed",payload=payload,sha256=_digest(payload))


def reweight(*,bank,mixtures):
    """Apply complex incident weights before power, radiation and port evaluation."""
    import numpy as np
    data = bank["payload"]
    if data["format"]!="yee-stack/1" or bank["sha256"]!=_digest(data):
        raise ValueError("wrong or damaged stack bank")
    case,state = data["case"],data["state"]
    names = state["names"]
    if (not isinstance(mixtures,dict) or not mixtures or any(
            not isinstance(k,str) or not k or not isinstance(v,dict) or set(v)!=set(names)
            for k,v in mixtures.items())):
        raise ValueError("specify every drive weight for each named mixture")
    coeff = yee_modes._complex([[v[name] for name in names] for v in mixtures.values()]).T
    if coeff.shape!=(len(names),len(mixtures)):
        raise ValueError("one complex pair per weight")
    direct,joint,total = (yee_modes._complex(state[k])@coeff for k in ("direct","joint","total"))
    keys = [(tuple(p),axis) for p,axis in state["keys"]]
    summary = dict(data["summary"],bank_sha256=bank["sha256"],mixtures=mixtures,
                   basis_relative_residual=dict(zip(names,state["residual"])))
    link = _background(state["t"],summary["nodes"],summary["layers"],summary["interface"]-.5)
    drives = [d for col in case["excitations"].values() for d in col]
    summary,read = _output(summary,keys,direct,joint,total,state["t"],state["center"],link,
                           case["cells"],drives,list(mixtures),state["material_edges"],None)
    return summary,read


def illuminate(*,bank,mixtures,windows):
    summary,read = reweight(bank=bank,mixtures=mixtures)
    summary["windows"] = [read(**w) for w in windows]
    return summary


def solve(*,windows,**case):
    summary,read = prepare(**case)
    if read is not None:
        summary["windows"] = [read(**w) for w in windows]
    return summary


def example():
    case = current.example()
    drives = case.pop("drives")
    for k in ("planes","modes","incident","absorber","wavelengths_nm"):
        del case[k]
    return dict(case,wavelength_nm=550,nodes=32,interface=6,
                layers=[dict(epsilon_r=1.69,cells=2),dict(epsilon_r=2.25)],
                excitations=dict(x=drives,y=[dict(d,axis="y",ijk=d["ijk"][1::-1]+[1]) for d in drives]),
                windows=[dict(index=-2,first=[0,0],shape=[4,4])])


if __name__=="__main__":
    action = {"--freeze":freeze,"--illuminate":illuminate}.get(sys.argv[1] if len(sys.argv)>1 else "",solve)
    json.dump(example() if sys.argv[1:]==["--example"] else action(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
