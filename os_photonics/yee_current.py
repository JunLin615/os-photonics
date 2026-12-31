"""Finite current histories on the infinite and absorbing Yee lattices."""
from itertools import product
import json
import math
import sys

from . import open3d, yee3d, yee_modes
from .yee3d import EPS, C, MU


def _key(p, axis):
    # open3d measures half pitches from the first cell centre.
    return tuple(2*x+(i == axis)-1 for i,x in enumerate(p)), axis


def _tensor(value, minimum):
    import numpy as np
    a = np.asarray(value)
    if a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError("use finite real constitutive data")
    if a.ndim == 0:
        a = a*np.eye(3)
    if a.shape != (3,3) or not np.array_equal(a,a.T) or np.linalg.eigvalsh(a)[0] < minimum:
        raise ValueError("use symmetric epsilon_r >= I and sigma_S_m >= 0")
    return a.astype(float)


class _Material:
    """Assemble the eight positive corner contributions of each voxel."""
    def __init__(self, cells, shape, backend="dense", linear_rtol=1e-10, max_iterations=200):
        import numpy as np
        self.edges = {}
        self.blocks = []
        self.poles = []
        seen = set()
        for c in cells:
            p = tuple(c["ijk"])
            if (set(c)-{"lorentz"} != {"ijk","epsilon_r","sigma_S_m"} or len(p) != 3 or p in seen
                    or any(type(x) != int or not 0 <= x < n for x,n in zip(p,shape))):
                raise ValueError("use distinct cells with epsilon_r and sigma_S_m")
            seen.add(p)
            er, sigma = _tensor(c["epsilon_r"],1), _tensor(c["sigma_S_m"],0)
            corners = []
            for vertex in product((0,1),repeat=3):
                triple = []
                for i in range(3):
                    node = tuple(x+(i!=j)*vertex[j] for j,x in enumerate(p))
                    triple.append(self.edges.setdefault(_key(node,i),len(self.edges)))
                corners.append(triple)
            for pole in c.get("lorentz",[]):
                if set(pole)!={"omega_rad_s","gamma_s_inv","delta_epsilon"}:
                    raise ValueError("supply isotropic Lorentz frequency, damping and strength")
                w,g,r = (pole[k] for k in ("omega_rad_s","gamma_s_inv","delta_epsilon"))
                if (not all(type(x) in (int,float) and math.isfinite(x) for x in (w,g,r))
                        or w<=0 or g<0 or r<=0):
                    raise ValueError("use passive Lorentz poles")
                self.poles.append((len(self.blocks),np.unique(corners),w,g,r))
            self.blocks.append((np.array(corners),er-np.eye(3),sigma))
        n = len(self.edges)
        self.backend = backend
        self.rtol = linear_rtol
        self.limit = max_iterations
        self.iterations = 0
        self.residual = 0.
        if n:
            self.ids, self.delta, self.conductivity = map(np.array,zip(*self.blocks))
        if backend == "fft":
            return
        if n > 640:
            raise ValueError("dense tensor mass supports up to 640 material edges")
        self.chi = np.zeros((n,n))
        self.sigma = np.zeros((n,n))
        for indices,delta,sigma in self.blocks:
            for ids in indices:
                key = np.ix_(ids,ids)
                self.chi[key] += delta/8
                self.sigma[key] += sigma/8

    def apply(self, tensor, vector):
        import numpy as np
        out = np.zeros_like(vector)
        np.add.at(out,self.ids,(vector[self.ids] @ tensor)/8)
        return out

    def updater(self, dt, dx, pad):
        """Correct the vacuum E increment before any receiver samples it."""
        import numpy as np
        n = len(self.edges)
        diagonal = np.ones(n)
        oscillators = []
        for j,ids,w,g,r in self.poles:
            strength = EPS*r*w*w
            denom = 1+g*dt/2+(w*dt/2)**2
            coupling = dt*.5*strength/denom
            diagonal[ids] += dt*coupling/(8*EPS)
            oscillators.append((j,ids,w,g,strength,denom,coupling,np.zeros(12),np.zeros(12)))
        if self.backend == "fft":
            from scipy.sparse.linalg import LinearOperator, cg
            block = self.delta+dt/(2*EPS)*self.conductivity
            op = LinearOperator((n,n),lambda x: diagonal*x+self.apply(block,x),dtype=float)
            def solve_mass(rhs):
                count = 0
                def tick(_):
                    nonlocal count
                    count += 1
                delta, info = cg(op,rhs,rtol=self.rtol,atol=0.,maxiter=self.limit,callback=tick)
                rel = float(np.linalg.norm(op@delta-rhs)/(np.linalg.norm(rhs) or 1.))
                self.iterations = max(self.iterations,count)
                self.residual = max(self.residual,rel)
                if info or not rel <= self.rtol:
                    raise ArithmeticError("transient material CG did not converge")
                return delta
            def conduct(x):
                return self.apply(self.conductivity,x)
        else:
            left = np.diag(diagonal)+self.chi+dt/(2*EPS)*self.sigma
            solve_mass = np.linalg.solve(left,np.eye(n)).__matmul__
            conduct = self.sigma.__matmul__
        groups = []
        xyz,axis = map(np.array,zip(*self.edges))
        for i in range(3):
            indices = np.flatnonzero(axis==i)
            groups.append((indices,tuple(((xyz[indices]+1)//2+pad).T)))
        old = np.zeros(n)
        loss = np.zeros(len(self.blocks))
        def update(e):
            raw = np.empty(n)
            for field,(ids,key) in zip(e,groups):
                raw[ids] = field[key]
            rhs = raw-old-dt/EPS*conduct(old)
            free = []
            for _,ids,w,_,_,denom,coupling,p,v in oscillators:
                free.append((v-dt*.5*w*w*p)/denom)
                rhs[ids] -= dt/(4*EPS)*(free[-1]+coupling*old[ids])
            delta = solve_mass(rhs)
            mid = old+delta/2
            v = mid[self.ids]
            loss[:] += dt*dx**3*np.sum((v@self.conductivity)*v,axis=(1,2))/8
            for velocity,(j,ids,_,g,strength,_,coupling,p,v) in zip(free,oscillators):
                current = velocity+coupling*mid[ids]
                p += dt*current
                v[:] = 2*current-v
                loss[j] += dt*dx**3*g*(current@current)/(4*strength)
            old[:] += delta
            for field,(ids,key) in zip(e,groups):
                field[key] = old[ids]
        return update, loss


def _pairs(a):
    import numpy as np
    return np.stack((a.real,a.imag),axis=-1).tolist()


def _fields(material, xyz, axes, t, omega, center, direct, nodes, *, incoming=None, operator=None):
    import numpy as np
    n = len(material.edges)
    scale = 1j*center/(EPS*omega)
    freq = omega/center
    pole = np.zeros(n,complex)
    for _,ids,w0,g,r in material.poles:
        pole[ids] += r*w0**2/(4*(w0**2-freq**2-1j*g*freq))
    log = dict(material_edges=n,all_edges=len(xyz),iterations=0,relative_residual=0.,
               converged=True)
    if material.backend=="fft":
        from scipy.sparse.linalg import LinearOperator, gmres
        propagate = operator or open3d._convolution(t,xyz,axes,nodes)
        blank = propagate(direct) if incoming is None else incoming
        if not n:
            return blank,blank,direct,log
        block = material.delta+scale*material.conductivity
        def moment(x):
            return material.apply(block,x)+pole*x
        def matvec(x):
            p = np.zeros_like(direct)
            p[:n] = moment(x)
            return x-propagate(p)[:n]
        op = LinearOperator((n,n),matvec,dtype=complex)
        history = []
        field,info = gmres(op,blank[:n],rtol=material.rtol,atol=0.,maxiter=material.limit,
                           restart=32,callback=history.append,callback_type="legacy")
        rel = float(np.linalg.norm(op@field-blank[:n])/(np.linalg.norm(blank[:n]) or 1.))
        log.update(iterations=len(history),relative_residual=rel,
                   converged=bool(info==0 and rel<=material.rtol))
        joint = direct.copy()
        joint[:n] += moment(field)
        return blank,(propagate(joint) if incoming is None else blank+propagate(joint)),joint,log
    # Keep receiver edges out of the dense source matrix.
    src = np.flatnonzero((np.arange(len(xyz))<n) | (direct!=0))
    if not len(src):
        return direct,direct,direct,log
    joint = direct.copy()
    if n:
        kernel = (open3d._dyadic(t,xyz[src],axes[src],nodes,(xyz[:n],axes[:n]))
                  if operator is None else operator(np.eye(n)))
        chi = material.chi+scale*material.sigma+np.diag(pole)
        rhs = kernel@direct[src] if incoming is None else incoming
        field = np.linalg.solve(np.eye(n)-kernel[:,:n]@chi,rhs)
        joint[:n] += chi@field
        if incoming is not None:
            return incoming,field,joint,log
    # Dense callers may put receivers on opposite sides of compact sources.
    extent = max((xyz.max(axis=0)-xyz[src].min(axis=0)).max(),
                 (xyz[src].max(axis=0)-xyz.min(axis=0)).max())
    green = open3d._green(t,int(extent)//2+2,nodes)
    batch = max(1,48000//len(src))
    values = []
    vectors = np.column_stack((direct,joint))[src]
    for start in range(0,len(xyz),batch):
        s = slice(start,start+batch)
        values.append(open3d._dyadic(t,xyz[src],axes[src],nodes,(xyz[s],axes[s]),green)@vectors)
    blank,total = np.vstack(values).T
    return blank,total,joint,log


def _cell_heat(material,t,omega,center,dx,total):
    """Integrated conductive and Lorentz work per material cell, J/Hz."""
    import numpy as np
    factor = 2*center/(MU*C)
    heat = np.zeros(len(material.blocks))
    if len(heat):
        v = total[material.ids]
        heat += center/(EPS*omega)*np.sum((v@material.conductivity)*v.conj(),axis=(1,2)).real/8
        freq = omega/center
        for j,ids,w0,g,r in material.poles:
            heat[j] += (r*w0**2/(w0**2-freq**2-1j*g*freq)).imag*np.sum(abs(total[ids])**2)/4
        heat *= factor*t*dx**2
    return heat


def _energy(material,xyz,axes,t,omega,center,dx,direct,joint,total,nodes,rays,*,sparse=False):
    import numpy as np
    factor = 2*center/(MU*C)
    heat = _cell_heat(material,t,omega,center,dx,total)
    work = float(factor*t*dx**2*np.vdot(direct,total).imag)
    mu,weights = np.polynomial.legendre.leggauss(nodes//2)
    xy = np.sqrt(1-mu[:,None]**2)*np.exp(2j*np.pi*np.arange(nodes)/nodes)
    shell = np.stack((xy.real,xy.imag,np.broadcast_to(mu[:,None],xy.shape)),axis=-1)
    if sparse:
        intensity = open3d._radiate(t,dx,xyz/2,axes,joint,shell.reshape(-1,3)).reshape(nodes//2,nodes)
    else:
        intensity = open3d._shell_radiation(t,dx,xyz,axes,joint,shell)
    radiated = float(factor*2*np.pi/nodes*(weights@intensity.sum(axis=1)))
    out = dict(source_J_Hz=work,radiated_J_Hz=radiated,cell_heat_J_Hz=heat.tolist(),
               residual_J_Hz=float(work-radiated-heat.sum()))
    if len(rays):
        q = 2*np.arcsin(t*rays/2)
        moment = joint[:,None]*np.eye(3)[axes]
        vector = np.array([np.exp(-.5j*(xyz@k))@moment for k in q])
        transverse = vector-rays*(vector*rays).sum(axis=1,keepdims=True)
        far = dx*t**2/(4*np.pi)*transverse
        angular = factor*np.sum(abs(far)**2,axis=1)/np.cos(q/2).prod(axis=1)
        out.update(shell_V_s=_pairs(far),differential_J_Hz_sr=angular.tolist())
    return out


def _open(request, material, planes, w, nodes, rays, *, angle=None):
    import numpy as np
    dx = request["pitch_nm"]*1e-9
    dt = request["courant"]*dx/C
    harmonic = angle is None
    if harmonic:
        angle = math.pi*C*dt/(w*1e-9)
    omega = 2*np.sin(angle)/dt
    t = omega*dx/C
    center = np.cos(angle)
    edges = material.edges.copy()
    weights = dt*np.exp(2j*angle*(np.arange(request["steps"])+.5))
    moments = {}
    for drive in request["drives"]:
        i = "xyz".index(drive["axis"])
        k = edges.setdefault(_key(drive["ijk"],i),len(edges))
        moments[k] = moments.get(k,0j)+1j*(weights@drive["J_A_m2"])/(EPS*omega)
    xyz = np.array([k[0] for k in edges])
    if np.ptp(xyz,axis=0).max()>40 or (material.backend=="dense" and len(edges)>2048):
        raise ValueError("limit sources and material to 20 pitches per axis (dense 2048 edges)")
    shape = request["shape"]
    source_count = len(edges)
    receivers = []
    for p in planes:
        i = "xyz".index(p["axis"])
        u,v = (i+1)%3,(i+2)%3
        size = (shape[u],shape[v])
        if max(size)>21:
            raise ValueError("limit receivers to 21 pitches per axis")
        points = []
        for a,b in product(*map(range,size)):
            ijk = [p["index"]]*3
            ijk[u],ijk[v] = a,b
            points.extend(edges.setdefault(k,len(edges)) for k in open3d._edges(ijk))
        receivers.append((p,u,v,size,points))
    xyz,axes = map(np.array,zip(*edges))
    if np.ptp(xyz,axis=0).max()>42:
        if material.backend=="fft" or any(
                np.ptp(np.vstack((xyz[:source_count],xyz[points])),axis=0).max()>42
                for _,_,_,_,points in receivers):
            raise ValueError("limit receivers and sources to a common 21 pitch span")
    direct = np.zeros(len(edges),complex)
    for i,value in moments.items():
        direct[i] = value
    blank,total,joint,log = _fields(material,xyz,axes,t,omega,center,direct,nodes)
    if harmonic:
        src = slice(source_count)
        log["energy"] = _energy(material,xyz[src],axes[src],t,omega,center,dx,
                                direct[src],joint[src],total[src],nodes,rays)
    out = [dict(request=request,wavelengths_nm=[w],planes=[]) for _ in range(2)]
    for p,u,v,size,points in receivers:
        for maps,values in zip(out,(blank,total)):
            e,zh = open3d._center(values[points],t)
            def pack(f):
                return [_pairs(f[:,[u,v]].T.reshape(2,*size))]
            maps["planes"].append(dict(p,basis=["xyz"[u],"xyz"[v]],
                E_V_s_m=pack(e*center),H_A_s_m=pack(zh/(MU*C))))
    return out,log


def _window(request, material, planes, waves, nodes, gate, samples):
    """Project damped discrete resolvent values directly onto a finite DFT window."""
    import numpy as np
    dt = request["courant"]*request["pitch_nm"]*1e-9/C
    times = np.arange(*gate)+.5
    phase = 2*np.pi*C*dt/(np.asarray(waves)*1e-9)
    alpha = 22/samples
    log = dict(samples=samples,damping_per_step=alpha,max_relative_residual=0.,
               max_iterations_used=0,converged=True)
    keys = ("E_V_s_m","H_A_s_m")
    # J is real. The ±frequency pair represents a real half-step field.
    # DC and Nyquist are self-paired after undoing the half-step phase.
    for j in range(samples//2+1):
        angle = np.pi*j/samples+.5j*alpha
        values,info = _open(request,material,planes,None,nodes,(),angle=angle)
        log["max_relative_residual"] = max(log["max_relative_residual"],info["relative_residual"])
        log["max_iterations_used"] = max(log["max_iterations_used"],info["iterations"])
        log["converged"] &= info["converged"]
        if not j:
            out = [dict(request=request,wavelengths_nm=waves,indices=gate,planes=[
                dict(p,basis=v["basis"]) for p,v in zip(planes,item["planes"])]) for item in values]
        weight = np.exp(1j*np.outer(phase-2*angle,times)).sum(axis=1)/samples
        mirror = np.exp(1j*np.outer(phase+2*angle.conjugate(),times)).sum(axis=1)/samples
        for item,acc in zip(values,out):
            for p,a in zip(item["planes"],acc["planes"]):
                for key in keys:
                    pair = np.asarray(p[key][0])
                    f = pair[...,0]+1j*pair[...,1]
                    term = weight[:,None,None,None]*f+mirror[:,None,None,None]*f.conj()
                    if j in (0,samples//2):
                        term *= .5
                    a[key] = a.get(key,0)+term
    for item in out:
        for p in item["planes"]:
            for key in keys:
                p[key] = _pairs(p[key])
    return out,log


def _pulse(request, material, planes, waves, absorber, gate):
    import numpy as np
    # Correct vacuum edges before collecting midpoints. Only use plane samples,
    # never the vacuum kernel's internal material or source energy diagnostics.
    previous = {}
    dt = request["courant"]*request["pitch_nm"]*1e-9/C
    add,finish = yee3d._projection(request,planes,dt,waves)
    correct,loss = None,np.empty(0)
    boundary = dict(absorber=absorber)
    if set(absorber)=={"vacuum_padding"}:
        pad = absorber["vacuum_padding"]
        if type(pad)!=int or pad<=request["steps"]:
            raise ValueError("isolate all material edges with padding greater than steps")
        boundary = absorber
    else:
        pad = absorber["layers"]
    if material.edges:
        correct,loss = material.updater(dt,request["pitch_nm"]*1e-9,pad)
    def observe(step,e,h,pad,dt):
        if h is not None and correct:
            correct(e)
        for i,f in yee3d._samples(planes,request["shape"],previous,e,h,pad):
            if gate[0]<=step<gate[1]:
                add(step,i,f)
    yee3d._solve(**request,cells=[],probes=[],**boundary,observe=observe)
    return dict(finish(),indices=gate),loss.tolist()


def _inputs(shape,steps,drives,backend,linear_rtol,max_iterations,rays,cells,courant,pitch_nm):
    for d in drives:
        i = d["axis"]
        if (set(d)!={"axis","ijk","J_A_m2"} or i not in ("x","y","z")
                or len(d["ijk"])!=3 or any(type(x)!=int or not int(axis!=i)<=x<n
                    for x,n,axis in zip(d["ijk"],shape,"xyz"))
                or len(d["J_A_m2"])!=steps
                or any(type(x) not in (int,float) or not math.isfinite(x) for x in d["J_A_m2"])):
            raise ValueError("use finite half-step edge current histories")
    import numpy as np
    if (backend not in ("dense","fft") or type(linear_rtol) not in (float,int) or not 0<linear_rtol<1
            or type(max_iterations)!=int or max_iterations<1):
        raise ValueError("invalid linear solver controls")
    if backend=="fft":
        try:
            import scipy.sparse.linalg
        except ModuleNotFoundError:
            return None
    rays = np.asarray(rays)
    if rays.shape!=(0,) and (rays.ndim!=2 or rays.shape[1]!=3 or rays.dtype.kind not in "fiu"
                      or not np.allclose(np.linalg.norm(rays,axis=1),1,atol=1e-10,rtol=0)):
        raise ValueError("use unit shell directions")
    material = _Material(cells,shape,backend,linear_rtol,max_iterations)
    dt = courant*pitch_nm*1e-9/C
    return material,rays,dt


def solve(*, source, shape, pitch_nm, courant, steps, cells, drives, planes, wavelengths_nm,
          modes, incident, absorber, valid_nm, nodes=24, floor=0., fields=False,
          method="both", backend="dense", linear_rtol=1e-10, max_iterations=200, rays=(),
          gate=None, contour_samples=None):
    """Share impressed currents and directional receivers. Return pulse units."""
    if open3d.np is None:
        return dict(status="missing_dependency",package="numpy")
    if (method not in ("both","open","pulse") or type(nodes)!=int or not 8<=nodes<=48
            or not isinstance(source,str) or not source.strip() or type(steps)!=int or steps<1
            or len(shape)!=3 or any(type(n)!=int or n<2 for n in shape)
            or not 0<courant<1/math.sqrt(3) or not 0<pitch_nm<math.inf or not drives
            or len(valid_nm)!=2 or not 0<valid_nm[0]<=valid_nm[1]<math.inf
            or incident not in modes or type(fields)!=bool):
        raise ValueError("invalid current study or quadrature controls")
    data = _inputs(shape,steps,drives,backend,linear_rtol,max_iterations,rays,cells,courant,pitch_nm)
    if data is None:
        return dict(status="missing_dependency",package="scipy")
    material,rays,dt = data
    yee3d._validate_planes(planes,shape)
    gate, = yee3d._windows(wavelengths_nm,None if gate is None else [gate],steps,dt)
    if contour_samples is not None and (method=="pulse" or type(contour_samples)!=int
            or contour_samples%2 or contour_samples<2*steps):
        raise ValueError("use an even contour_samples >= twice the record length with open or both")
    for p in planes:
        if any(c["ijk"]["xyz".index(p["axis"])]==p["index"] for c in cells):
            raise ValueError("place receiving planes in vacuum")
    request = dict(source=source,shape=shape,pitch_nm=pitch_nm,courant=courant,steps=steps,drives=drives)
    result = dict(request=dict(request,cells=cells,planes=planes,wavelengths_nm=wavelengths_nm,
        modes=modes,incident=incident,absorber=absorber,valid_nm=valid_nm,nodes=nodes,floor=floor,
        fields=fields,method=method,backend=backend,linear_rtol=linear_rtol,
        max_iterations=max_iterations,rays=rays.tolist(),gate=gate,contour_samples=contour_samples),
        dt_s=dt,phase="exp(-iwt)",time_origin="pulse_start",
        unit="J/Hz",lines=[],grid_refinement_verified=False)
    rows = []
    for w in wavelengths_nm:
        t = 2*math.sin(math.pi*C*dt/(w*1e-9))/courant
        row = dict(wavelength_nm=w,status="computed")
        result["lines"].append(row)
        if not valid_nm[0]<=w<=valid_nm[1]:
            row["status"] = "outside_common_band"
        elif method!="pulse" and not .15<=t<=1:
            row["status"] = "outside_lattice_band"
        elif method!="pulse" and any(g==0 and abs(w0-2*math.tan(math.pi*C*dt/(w*1e-9))/dt)
                <= 1e-14*w0 for _,_,w0,g,_ in material.poles):
            row["status"] = "singular"
        else:
            rows.append(row)

    def read(blank,sample,target):
        ref,signal = [yee_modes.receive(maps=x,index=1.,modes=modes) for x in (blank,sample)]
        ratios = yee_modes.transfer(signal=signal,reference=ref,incident=incident,floor=floor)
        for r,a,b,q in zip(target,ref["lines"],signal["lines"],ratios["lines"]):
            q.update(reference=a,signal=b)
            if q["unresolved"]:
                r["status"] = "unresolved"
            yield q

    if rows and method!="open":
        if not isinstance(absorber,dict):
            raise ValueError("give an open absorber for transient propagation")
        args = planes,[r["wavelength_nm"] for r in rows],absorber,gate
        blank,_ = _pulse(request,_Material([],shape),*args)
        sample,result["cell_dissipated_J"] = _pulse(request,material,*args)
        if backend=="fft":
            result["pulse_mass"] = dict(max_iterations_used=material.iterations,
                                        max_relative_residual=material.residual)
        for row,q in zip(rows,read(blank,sample,rows)):
            row["pulse"] = q
        if fields:
            result["pulse_maps"] = [blank,sample]
    if rows and contour_samples is not None:
        window,result["contour"] = _window(request,material,planes,
            [r["wavelength_nm"] for r in rows],2*nodes,gate,contour_samples)
        for row,q in zip(rows,read(*window,rows)):
            row["window"] = q
            if not result["contour"]["converged"]:
                row["status"] = "unresolved"
        if fields:
            result["window_maps"] = window
    if method!="pulse":
        for row in rows:
            for key,count in (("coarse",nodes),("fine",2*nodes)):
                maps,log = _open(request,material,planes,row["wavelength_nm"],count,rays)
                if not log["converged"]:
                    row["status"] = "unresolved"
                row[key] = next(read(*maps,[row]))
                row[key].update(log)
            if fields:
                row["open_maps"] = maps
            def difference(a,b):
                if a["unresolved"] or b["unresolved"]:
                    return None
                return {name:_pairs(complex(*value["amplitude"])-
                                      complex(*b["channels"][name]["amplitude"]))
                        for name,value in a["channels"].items()}
            row["fine_minus_coarse"] = difference(row["fine"],row["coarse"])
            if method=="both":
                row["pulse_minus_open"] = difference(row["pulse"],row["fine"])
                if contour_samples is not None:
                    row["pulse_minus_window"] = difference(row["pulse"],row["window"])
    json.dumps(result,allow_nan=False)
    return result


def example():
    """Two unlike reciprocal voxels under a finite, charge-balanced sheet."""
    import numpy as np
    t = np.arange(-16,17)
    history = (1e10*t*np.exp(-(t/4)**2)).tolist()+[0.]*127
    def mode(i):
        a = np.zeros((2,4,4))
        a[i] = 1
        return dict(plane=0,direction="forward",E=_pairs(a))
    return dict(source="synthetic finite current sheet",shape=[4,4,6],pitch_nm=50,
        courant=.5,steps=len(history),valid_nm=[500,700],wavelengths_nm=[450,550,600],nodes=16,
        cells=[dict(ijk=[1,1,3],epsilon_r=[[2,.4,0],[.4,2.2,0],[0,0,1.7]],
                    sigma_S_m=[[6000,800,0],[800,5000,0],[0,0,3000]]),
               dict(ijk=[2,1,3],epsilon_r=1.7,sigma_S_m=3000)],
        drives=[dict(axis="x",ijk=[a,b,1],J_A_m2=history)
                for a,b in product(range(4),range(1,4))],
        planes=[dict(axis="z",index=5)],modes=dict(x=mode(0),y=mode(1)),incident="x",
        absorber=dict(method="pml",layers=6,strength=12))


if __name__=="__main__":
    json.dump(example() if sys.argv[1:]==["--example"] else solve(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
