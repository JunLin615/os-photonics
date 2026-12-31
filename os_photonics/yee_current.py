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
    def __init__(self, cells, shape):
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
        if n > 640:
            raise ValueError("dense tensor mass supports up to 640 material edges")
        self.chi = np.zeros((n,n))
        self.sigma = np.zeros((n,n))
        for indices,delta,sigma in self.blocks:
            for ids in indices:
                key = np.ix_(ids,ids)
                self.chi[key] += delta/8
                self.sigma[key] += sigma/8

    def updater(self, dt, dx, pad):
        """Correct the vacuum E increment before any receiver samples it."""
        import numpy as np
        n = len(self.edges)
        left = np.eye(n)+self.chi+dt/(2*EPS)*self.sigma
        oscillators = []
        for j,ids,w,g,r in self.poles:
            strength = EPS*r*w*w
            denom = 1+g*dt/2+(w*dt/2)**2
            coupling = dt*.5*strength/denom
            left[ids,ids] += dt*coupling/(8*EPS)
            oscillators.append((j,ids,w,g,strength,denom,coupling,np.zeros(12),np.zeros(12)))
        inverse = np.linalg.solve(left,np.eye(n))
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
            rhs = raw-old-dt/EPS*(self.sigma@old)
            free = []
            for _,ids,w,_,_,denom,coupling,p,v in oscillators:
                free.append((v-dt*.5*w*w*p)/denom)
                rhs[ids] -= dt/(4*EPS)*(free[-1]+coupling*old[ids])
            delta = inverse @ rhs
            mid = old+delta/2
            for j,(indices,_,sigma) in enumerate(self.blocks):
                v = mid[indices]
                loss[j] += dt*dx**3*np.sum((v@sigma)*v)/8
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


def _open(request, material, planes, w, nodes):
    import numpy as np
    dx = request["pitch_nm"]*1e-9
    dt = request["courant"]*dx/C
    angle = math.pi*C*dt/(w*1e-9)
    omega = 2*math.sin(angle)/dt
    t = omega*dx/C
    center = math.cos(angle)
    n = len(material.edges)
    edges = material.edges.copy()
    weights = dt*np.exp(2j*angle*(np.arange(request["steps"])+.5))
    moments = {}
    for drive in request["drives"]:
        i = "xyz".index(drive["axis"])
        k = edges.setdefault(_key(drive["ijk"],i),len(edges))
        moments[k] = moments.get(k,0j)+1j*(weights@drive["J_A_m2"])/(EPS*omega)
    xyz,axes = map(np.array,zip(*edges))
    if np.ptp(xyz,axis=0).max() > 40 or len(edges) > 2048:
        raise ValueError("limit source and material to 20 pitches per axis and 2048 edges")
    direct = np.zeros(len(edges),complex)
    for i,value in moments.items():
        direct[i] = value
    joint = direct.copy()
    if n:
        kernel = open3d._dyadic(t,xyz,axes,nodes,(xyz[:n],axes[:n]))
        chi = material.chi+1j*center/(EPS*omega)*material.sigma
        freq = omega/center
        for _,ids,w0,g,r in material.poles:
            chi[ids,ids] += r*w0**2/(4*(w0**2-freq**2-1j*g*freq))
        field = np.linalg.solve(np.eye(n)-kernel[:,:n]@chi,kernel@direct)
        joint[:n] += chi@field

    out = [dict(request=request,wavelengths_nm=[w],planes=[]) for _ in range(2)]
    shape = request["shape"]
    for p in planes:
        i = "xyz".index(p["axis"])
        u,v = (i+1)%3,(i+2)%3
        size = (shape[u],shape[v])
        points = []
        for a,b in product(*map(range,size)):
            ijk = [p["index"]]*3
            ijk[u],ijk[v] = a,b
            points.extend(open3d._edges(ijk))
        x,j = map(np.array,zip(*points))
        extent = int(np.ptp(np.vstack([xyz,x]),axis=0).max())
        if extent > 42:
            raise ValueError("limit receiver and sources to a common 21 pitch span")
        values = []
        src = np.column_stack((direct,joint))
        green = open3d._green(t,extent//2+2,nodes)
        batch = max(1,48000//len(edges))
        for start in range(0,len(x),batch):
            s = slice(start,start+batch)
            values.append(open3d._dyadic(t,xyz,axes,nodes,(x[s],j[s]),green)@src)
        for maps,edges_at_plane in zip(out,np.vstack(values).T):
            e,zh = open3d._center(edges_at_plane,t)
            def pack(f):
                return [_pairs(f[:,[u,v]].T.reshape(2,*size))]
            maps["planes"].append(dict(p,basis=["xyz"[u],"xyz"[v]],
                E_V_s_m=pack(e*center),H_A_s_m=pack(zh/(MU*C))))
    return out


def _pulse(request, material, planes, waves, absorber):
    import numpy as np
    # Correct vacuum edges before collecting midpoints. Only use plane samples,
    # never the vacuum kernel's internal material or source energy diagnostics.
    previous = {}
    dt = request["courant"]*request["pitch_nm"]*1e-9/C
    add,finish = yee3d._projection(request,planes,dt,waves)
    correct,loss = None,np.empty(0)
    if material.edges:
        correct,loss = material.updater(dt,request["pitch_nm"]*1e-9,absorber["layers"])
    def observe(step,e,h,pad,dt):
        if h is not None and correct:
            correct(e)
        for i,f in yee3d._samples(planes,request["shape"],previous,e,h,pad):
            add(step,i,f)
    yee3d._solve(**request,cells=[],probes=[],absorber=absorber,observe=observe)
    return finish(),loss.tolist()


def solve(*, source, shape, pitch_nm, courant, steps, cells, drives, planes, wavelengths_nm,
          modes, incident, absorber, valid_nm, nodes=24, floor=0., fields=False,
          method="both"):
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
    for d in drives:
        i = d["axis"]
        if (set(d)!={"axis","ijk","J_A_m2"} or i not in ("x","y","z")
                or len(d["ijk"])!=3 or any(type(x)!=int or not int(axis!=i)<=x<n
                    for x,n,axis in zip(d["ijk"],shape,"xyz"))
                or len(d["J_A_m2"])!=steps
                or any(type(x) not in (int,float) or not math.isfinite(x) for x in d["J_A_m2"])):
            raise ValueError("use finite half-step edge current histories")
    material = _Material(cells,shape)
    dt = courant*pitch_nm*1e-9/C
    yee3d._validate_planes(planes,shape)
    yee3d._windows(wavelengths_nm,None,steps,dt)
    for p in planes:
        if any(c["ijk"]["xyz".index(p["axis"])]==p["index"] for c in cells):
            raise ValueError("place receiving planes in vacuum")
    request = dict(source=source,shape=shape,pitch_nm=pitch_nm,courant=courant,steps=steps,drives=drives)
    result = dict(request=dict(request,cells=cells,planes=planes,wavelengths_nm=wavelengths_nm,
        modes=modes,incident=incident,absorber=absorber,valid_nm=valid_nm,nodes=nodes,floor=floor,
        fields=fields,method=method),dt_s=dt,phase="exp(-iwt)",time_origin="pulse_start",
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
        args = planes,[r["wavelength_nm"] for r in rows],absorber
        blank,_ = _pulse(request,_Material([],shape),*args)
        sample,result["cell_dissipated_J"] = _pulse(request,material,*args)
        for row,q in zip(rows,read(blank,sample,rows)):
            row["pulse"] = q
        if fields:
            result["pulse_maps"] = [blank,sample]
    if method!="pulse":
        for row in rows:
            for key,count in (("coarse",nodes),("fine",2*nodes)):
                maps = _open(request,material,planes,row["wavelength_nm"],count)
                row[key] = next(read(*maps,[row]))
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
