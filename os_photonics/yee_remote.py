"""Finite current, tensor scatterer and independent open Yee receiver windows."""
from functools import lru_cache
import json
import math
import sys

from . import open3d, yee_current as current, yee3d, yee_modes
from .yee3d import EPS, MU, C


def _kernel(t, nodes):
    """Outgoing scalar Green values at integer displacement, no enclosing box."""
    import numpy as np
    # The small cube uses the 3-D deformed contour. For more distant
    # offsets take the outgoing residue in the longest direction z.
    near = open3d._green(t,23,max(64,2*nodes,int(24/t)))
    width = 8

    @lru_cache(maxsize=4)
    def quadrature(k):
        # p_i = 2 sin(q_i/2). First quadrant, normal shell coordinate
        # s=p_z or p_z=i*s. Use the same rule across each distance bin.
        lo = width*k
        count = nodes+int(t*(lo+width))
        a,w = np.polynomial.legendre.leggauss(count)
        phi = np.pi*(a+1)/4
        limit = min(1.6,2*np.sinh(16/lo))
        r = .5*(1+a)
        s = np.concatenate((t*r,1j*limit*r))
        dw = np.concatenate((1j*t*w,limit*w))/2
        radial = np.sqrt((t*t-s*s).real)
        x = 2*np.arcsin(radial[:,None]*np.cos(phi)/2)
        y = 2*np.arcsin(radial[:,None]*np.sin(phi)/2)
        z = 2*np.arcsin(s/2)
        weight = dw[:,None]*w/(8*np.pi*np.cos(z[:,None]/2)*np.cos(x/2)*np.cos(y/2))
        d = lo+np.arange(width)
        return x.ravel(),y.ravel(),(np.exp(1j*d[:,None,None]*z[:,None])*weight).reshape(width,-1)

    @lru_cache(maxsize=256)
    def cube(i,j,k):
        x,y,w = quadrature(k)
        a = np.cos(np.outer(i*width+np.arange(width),x))
        b = np.cos(np.outer(j*width+np.arange(width),y))
        return np.stack([(a*v)@b.T for v in w],axis=-1)

    def block(origin,shape):
        # Dense rectangular offset block. Addressing after abs and sorting
        # exploits cubic symmetry and reuses values across window calls.
        pos = np.sort(abs(np.indices(shape).reshape(3,-1).T+origin),axis=1)
        local = pos[:,2]<24
        values = np.empty(len(pos),complex)
        values[local] = near[tuple(pos[local].T)]
        idx = np.flatnonzero(~local)
        if len(idx):
            code = pos[idx]//width
            ordered = np.lexsort(code.T)
            for part in np.split(ordered,np.flatnonzero(np.diff(code[ordered],axis=0).any(axis=1))+1):
                q = idx[part]
                values[q] = cube(*code[part[0]])[tuple((pos[q]%width).T)]
        return values.reshape(shape)
    return block


def _operator(t, green, source, target):
    """FFT links between occupied blocks, omitting all intervening space."""
    import numpy as np
    def chunks(keys):
        xyz,axes = map(np.array,zip(*keys))
        address = xyz//2
        groups = {}
        for i,key in enumerate(address//12):
            groups.setdefault(tuple(key),[]).append(i)
        for ids in groups.values():
            base = address[ids].min(axis=0)
            local = address[ids]-base
            yield ids,base,local.max(axis=0),(*local.T,axes[ids])
    left,right = list(chunks(source)),list(chunks(target))
    dims = (0,1,2)

    @lru_cache(maxsize=4)
    def symbol(i,j):
        _,a,u,_ = left[i]
        _,b,v,_ = right[j]
        shape = tuple(u+v+1)
        # Signed differences span [-u,v]. Store those in modular order.
        value = green(b-a-u-1,tuple(u+v+3))
        blocks = np.empty((*shape,3,3),complex)
        for p in dims:
            for q in dims:
                # For unequal axes, p has parity zero in the target
                # and q has parity zero in the source.
                d = [1,1,1]
                def sample(dp,dq):
                    s = d.copy()
                    s[p] += dp
                    s[q] += dq
                    return value[tuple(slice(x,x+n) for x,n in zip(s,shape))]
                if p==q:
                    item = (t*t-2)*sample(0,0)+sample(1,0)+sample(-1,0)
                else:
                    item = sample(0,1)-sample(0,0)-sample(-1,1)+sample(-1,0)
                blocks[...,p,q] = item
        return np.fft.fftn(np.roll(blocks,-u,axis=dims),axes=dims)

    def apply(vector):
        vector = np.asarray(vector)
        columns = vector.reshape(len(source),-1)
        result = np.zeros((len(target),columns.shape[1]),complex)
        for i,(ids,a,u,src) in enumerate(left):
            for j,(rows,b,v,dst) in enumerate(right):
                op = symbol(i,j)
                for c in range(columns.shape[1]):
                    grid = np.zeros(op.shape[:-1],complex)
                    grid[src] = columns[ids,c]
                    fft = np.einsum("...ij,...j->...i",op,np.fft.fftn(grid,axes=dims))
                    result[rows,c] += np.fft.ifftn(fft,axes=dims)[dst]
        return result if vector.ndim==2 else result[:,0]
    return apply


def prepare(*, wavelength_nm, **case):
    """Solve one frequency and return a summary and a reusable vacuum window reader."""
    error, solve_line = _setup(**case)
    if error:
        return error, None
    return solve_line(wavelength_nm)


def _setup(*,source,shape,pitch_nm,courant,steps,cells,drives,valid_nm,
           nodes=24,backend="fft",linear_rtol=1e-10,max_iterations=200,rays=()):
    """Validate and discretize the common material once per spectral batch."""
    if open3d.np is None:
        return dict(status="missing_dependency",package="numpy"),None
    import numpy as np
    if (type(nodes)!=int or not 8<=nodes<=96 or not isinstance(source,str) or not source.strip()
            or type(steps)!=int or steps<1 or not drives or len(shape)!=3
            or any(type(n)!=int or not 2<=n<=2**31 for n in shape)
            or not 0<courant<1/math.sqrt(3) or not 0<pitch_nm<math.inf
            or len(valid_nm)!=2 or not 0<valid_nm[0]<=valid_nm[1]<math.inf):
        raise ValueError("invalid open lattice study")
    data = current._inputs(shape,steps,drives,backend,linear_rtol,max_iterations,rays,cells,courant,pitch_nm)
    if data is None:
        return dict(status="missing_dependency",package="scipy"),None
    material,rays,dt = data
    def solve_line(wavelength_nm, *, freeze=False):
        return _line(wavelength_nm, source, pitch_nm, steps, cells, drives, valid_nm,
                     nodes, backend, material, rays, dt, freeze)
    return None, solve_line


def _line(wavelength_nm, source, pitch_nm, steps, cells, drives, valid_nm,
          nodes, backend, material, rays, dt, freeze):
    import numpy as np
    yee3d._windows([wavelength_nm],None,steps,dt)
    dx = pitch_nm*1e-9
    angle = math.pi*C*dt/(wavelength_nm*1e-9)
    omega = 2*np.sin(angle)/dt
    t = omega*dx/C
    center = np.cos(angle)
    summary = dict(source=source,pitch_nm=pitch_nm,wavelength_nm=wavelength_nm,dt_s=dt,
                   time_origin="pulse_start",phase="exp(-iwt)",unit="J/Hz",nodes=nodes,
                   backend=backend,grid_refinement_verified=False)
    if not valid_nm[0]<=wavelength_nm<=valid_nm[1]:
        return dict(summary,status="outside_common_band"),None
    if not .15<=t<=1:
        return dict(summary,status="outside_lattice_band"),None
    if any(g==0 and abs(w0-omega/center)<=1e-14*w0 for _,_,w0,g,_ in material.poles):
        return dict(summary,status="singular"),None

    weights = dt*np.exp(2j*angle*(np.arange(steps)+.5))
    impressed = {}
    for drive in drives:
        key = current._key(drive["ijk"],"xyz".index(drive["axis"]))
        value = 1j*(weights@drive["J_A_m2"])/(EPS*omega)
        impressed[key] = impressed.get(key,0j)+value
    direct = np.array(list(impressed.values()))
    xyz = np.array([k[0] for k in (*material.edges,*impressed)])
    low,high = xyz.min(axis=0),xyz.max(axis=0)
    if (high-low).max()>512:
        raise ValueError("limit source and material edge separations to 256 pitches per axis")
    green = _kernel(t,nodes)
    # Keep coincident material and impressed moments separate. The work
    # sum sees the total field, while heat uses just the material edge list.
    edges = list(material.edges)
    if edges:
        blank = _operator(t,green,impressed,edges)(direct)
        op = _operator(t,green,edges,edges)
        _,field,induced,log = current._fields(material,*map(np.array,zip(*edges)),t,omega,center,
            np.zeros_like(blank),nodes,incoming=blank,operator=op)
    else:
        field = induced = np.empty(0,complex)
        log = dict(converged=True,iterations=0,relative_residual=0.,material_edges=0)
    keys = edges+list(impressed)
    # Accumulate shared edges before depositing into a convolution block.
    unique = dict(material.edges)
    for k in impressed:
        unique.setdefault(k,len(unique))
    vectors = np.zeros((len(unique),2),complex)
    for k,value in impressed.items():
        vectors[unique[k],:] = value
    vectors[:len(edges),1] += induced
    work = _operator(t,green,unique,impressed)(vectors[:,1])
    energy = current._energy(material,*map(np.array,zip(*keys)),t,omega,center,dx,
        np.r_[np.zeros_like(induced),direct],np.r_[induced,direct],np.r_[field,work],
        nodes,rays,sparse=True)
    summary.update(log,all_edges=len(unique),source_edges=len(impressed),energy=energy,
                   status="computed" if log["converged"] else "unresolved")
    json.dumps(summary,allow_nan=False)
    if freeze:
        # Keep impressed and induced terms separate, even on coincident edges.
        return summary, dict(t=float(t),center=float(center),edges=edges,
                             impressed=list(impressed),direct=current._pairs(direct),
                             induced=current._pairs(induced),field=current._pairs(field))
    return summary, _reader(cells,t,center,green,unique,impressed,vectors)


def _restore(remote, state):
    """Rebuild only the outgoing Green function and source columns."""
    import numpy as np
    def unpack(keys, pairs):
        if len(keys)!=len(pairs):
            raise ValueError("inconsistent stored edge count")
        return {(tuple(x),a):complex(*z) for (x,a),z in zip(keys,pairs)}
    induced = unpack(state["edges"],state["induced"])
    impressed = unpack(state["impressed"],state["direct"])
    unique = dict.fromkeys((*induced,*impressed))
    vectors = np.asarray([[impressed.get(k,0j),impressed.get(k,0j)+induced.get(k,0j)]
                          for k in unique],complex)
    t = state["t"]
    green = _kernel(t,remote.get("nodes",24))
    return _reader(remote["cells"],t,state["center"],green,unique,impressed,vectors)


def _reader(cells,t,center,green,unique,impressed,vectors):
    import numpy as np
    xyz = np.array([k[0] for k in unique])
    low,high = xyz.min(axis=0),xyz.max(axis=0)
    occupied = {tuple(c["ijk"]) for c in cells}

    def read(*,axis,index,first,shape):
        if (axis not in ("x","y","z") or type(index)!=int or len(first)!=2 or len(shape)!=2
                or any(type(n)!=int or n<=0 for n in shape) or any(type(n)!=int for n in first)):
            raise ValueError("supply axis, index, integer first and positive shape")
        i = "xyz".index(axis)
        u,v = (i+1)%3,(i+2)%3
        for j,start,length in ((i,index,1),(u,first[0],shape[0]),(v,first[1],shape[1])):
            if 2*start<int(high[j])-512 or 2*(start+length-1)>int(low[j])+512:
                raise ValueError("keep window centres within 256 pitches per axis of every edge")
        points = []
        target = {}
        for a in range(first[0],first[0]+shape[0]):
            for b in range(first[1],first[1]+shape[1]):
                ijk = [index]*3
                ijk[u],ijk[v] = a,b
                if tuple(ijk) in occupied:
                    raise ValueError("place receiving windows in vacuum")
                for k in open3d._edges(ijk):
                    if k in impressed:
                        raise ValueError("receiving windows cannot touch impressed edges")
                    points.append(target.setdefault(k,len(target)))
        result = dict(axis=axis,index=index,first=list(first),shape=list(shape),
                      basis=["xyz"[u],"xyz"[v]])
        pair = _operator(t,green,unique,target)(vectors)
        for name,values in zip(("reference","signal"),pair.T):
            e,zh = open3d._center(values[points],t)
            def pack(f):
                return current._pairs(f[:,[u,v]].T.reshape(2,*shape))
            result[name] = dict(E_V_s_m=pack(center*e),H_A_s_m=pack(zh/(MU*C)))
        json.dumps(result,allow_nan=False)
        return result
    return read


def _cross(e,h):
    return (e[0]*h[1].conj()-e[1]*h[0].conj()).sum()


def receive(*,window,pitch_nm,ports):
    """Signed spectral flux and finite-window reciprocal power overlaps."""
    import numpy as np
    area = (pitch_nm*1e-9)**2
    if not 0<area<math.inf or pitch_nm<=0 or not isinstance(ports,dict):
        raise ValueError("give positive pitch and a dictionary of named port fields")

    def tangential(data):
        e,h = (yee_modes._complex(data[key]) for key in ("E_V_s_m","H_A_s_m"))
        if e.shape!=h.shape or e.shape!=(2,*window["shape"]):
            raise ValueError("expected matching tangential fields on the same window")
        return e,h
    result = {}
    for label in ("reference","signal"):
        e,h = tangential(window[label])
        channels = {}
        for name,port in ports.items():
            a,b = tangential(port)
            power = float(2*area*_cross(a,b).real)
            if not power:
                raise ValueError("need nonzero signed template flux")
            # Symmetric Hermitian form. Self-overlap is the absolute
            # square root of template energy in either propagation sense.
            z = np.sign(power)*area*(_cross(e,b)+_cross(a,h).conjugate())/math.sqrt(abs(power))
            channels[name] = dict(amplitude=yee_modes._pair(z),overlap_J_Hz=float(abs(z)**2),
                                  template_signed_J_Hz=power)
        result[label] = dict(signed_J_Hz=float(2*area*_cross(e,h).real),channels=channels)
    json.dumps(result,allow_nan=False)
    return result


def solve(*,windows,**case):
    """Read independent finite rectangles, optionally with complex port references."""
    summary,read = prepare(**case)
    if read is None:
        return summary
    summary["windows"] = []
    for spec in windows:
        controls = dict(spec)
        ports = controls.pop("ports",{})
        window = read(**controls)
        window["receiver"] = receive(window=window,pitch_nm=case["pitch_nm"],ports=ports)
        summary["windows"].append(window)
    return summary


def example():
    """Synthetic finite tensor pair separated from the source and both receivers."""
    base = current.example()
    for k in ("planes","modes","incident","absorber","wavelengths_nm"):
        del base[k]
    for cell in base["cells"]:
        cell["ijk"][2] = 32
    return dict(base,shape=[4,4,34],wavelength_nm=550,nodes=48,rays=[[0,0,1],[0,0,-1]],
                windows=[dict(axis="z",index=67,first=[-8,-8],shape=[28,18]),
                         dict(axis="y",index=-28,first=[30,-4],shape=[6,8])])


if __name__=="__main__":
    json.dump(example() if sys.argv[1:]==["--example"] else solve(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
