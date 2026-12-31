"""Mixed Whitney/P1 modes and reciprocal power projection on PEC sections."""
from collections import Counter
from itertools import combinations
import hashlib
import json
import math
import sys

from . import tetra_guide as guide
from .pupil_overlap import _orient, _pairs
from .yee3d import C, MU


def _rectangle(*, width_nm, height_nm, cells_xy, origin_nm=(0,0)):
    if len(cells_xy) != 2 or len(origin_nm) != 2 or any(
            type(i) is not int or i < 1 for i in cells_xy):
        raise ValueError("expected xy origin and positive integer cell counts")
    axes = []
    for length,m,origin in zip((width_nm,height_nm),cells_xy,origin_nm):
        step = guide._real(length,positive=True)/m
        axes.append([guide._real(origin)+step*i for i in range(m+1)])
    axes.append([0.,min(width_nm,height_nm)])
    nx,ny = cells_xy
    return guide.tetra_mesh.box(axes_nm=axes,
                                regions=[[["fill"] for _ in range(ny)] for _ in range(nx)])


def modes(*, mesh=None, boundary=None, rectangle=None, frequency_Hz, n, count,
          min_neff=0., evanescent_count=0):
    """Solve for forward unit-W modes, fields at the three corners of each face."""
    import numpy as np
    from scipy.linalg import eig, solve
    if rectangle is not None:
        if mesh is not None or boundary is not None:
            raise ValueError("choose rectangle or mesh with boundary")
        mesh,boundary,n = _rectangle(**rectangle),"zmin",dict(fill=guide._real(n,positive=True))
    if mesh is None or boundary is None:
        raise ValueError("expected section geometry")
    s = guide.section(mesh=mesh, boundary=boundary)
    f = guide._real(frequency_Hz, positive=True)
    lower = guide._real(min_neff)
    if type(count) is not int or count < 1 or lower < 0 or not set(s["regions"]) <= n.keys():
        raise ValueError("supply positive count, nonnegative min_neff and all indices")
    if type(evanescent_count) is not int or evanescent_count < 0:
        raise ValueError("expected a nonnegative evanescent_count")
    k = 2*math.pi*f*1.e-9/C
    xy = np.asarray(s["vertices_nm"])
    mult = Counter(e for t in s["triangles"] for e in combinations(sorted(t), 2))
    if max(mult.values()) > 2:
        raise ValueError("non-manifold section")
    rim = {i for e,m in mult.items() if m == 1 for i in e}
    nodes = sorted(set(range(len(xy)))-rim)
    edges = {e:i for i,e in enumerate(mult)}
    free = [i for e,i in edges.items() if mult[e] == 2]
    if not free:
        raise ValueError("refine mesh to resolve interior edges")
    mass, op = np.zeros((2,len(edges),len(edges)))
    grad, weighted = np.zeros((2,len(edges),len(xy)))
    scalar = np.zeros((len(xy),len(xy)))
    pieces = []
    for tri, label in zip(s["triangles"],s["regions"]):
        eps = guide._real(n[label],positive=True)**2
        d = (xy[tri[1:]]-xy[tri[0]])*k
        area = abs(np.linalg.det(d))/2
        g = np.linalg.solve(d,[[-1,1,0],[-1,0,1]]).T
        ids, w, curl = [], np.zeros((3,2,3)), []
        for a,(i,j) in enumerate(combinations(sorted(range(3),key=tri.__getitem__),2)):
            ids.append(edges[tri[i],tri[j]])
            w[i,:,a], w[j,:,a] = g[j], -g[i]
            curl.append(2*np.linalg.det(g[[i,j]]))
        m = area*(1+np.eye(3))/12
        gram = np.einsum("ida,ij,jdb->ab",w,m,w)
        cross = area/3*w.sum(axis=0).T @ g.T
        mass[np.ix_(ids,ids)] += gram
        op[np.ix_(ids,ids)] += eps*gram-area*np.outer(curl,curl)
        grad[np.ix_(ids,tri)] += cross
        weighted[np.ix_(ids,tri)] += eps*cross
        scalar[np.ix_(tri,tri)] += eps*m
        pieces.append((tri,ids,g,w,np.array(curl)))
    # Dimensionless coordinates k(x,y). Weak divergence determines Ez=-i D t/b.
    D = (solve(scalar[np.ix_(nodes,nodes)],weighted[np.ix_(free,nodes)].T,
               assume_a="pos") if nodes else np.zeros((0,len(free))))
    sub = np.ix_(free,free)
    A = op[sub] - grad[np.ix_(free,nodes)] @ D
    values, vec = eig(A,mass[sub])
    if not np.isfinite(values).all():
        raise ArithmeticError("singular section pencil")
    real = abs(values.imag) <= 1.e-10*(1+abs(values.real))
    eligible = np.flatnonzero(real & (values.real > lower**2))
    keep = eligible[np.argsort(values.real[eligible])[::-1]][:count]
    propagating = len(keep)
    decaying = np.flatnonzero(real & (values.real < 0))
    tail = decaying[np.argsort(values.real[decaying])[::-1]][:evanescent_count]
    keep = np.concatenate([keep,tail])
    b = np.sqrt(values.real[keep].astype(complex))
    t = np.zeros((len(edges),len(b)),complex)
    t[free] = vec[:,keep]
    # Integrated E_i* x H_j = t_i^H op t_j / (Z b_j k_SI²).
    metric = op[sub]/(2*MU*C*(k*1.e9)**2)
    # Normalize evanescent modes by the magnitude of the reactive flux.
    # TE and TM may have opposite signs at the same decay constant.
    signed = []
    for j in range(len(b)):
        v = t[free,j]
        for i in range(j):
            if abs(b[i]-b[j]) < 1.e-10:
                u = t[free,i]
                v -= u*(u.conj() @ metric @ v)/(signed[i]*abs(b[i]))
        norm = (v.conj() @ metric @ v).real/abs(b[j])
        signed.append(float(np.sign(norm)))
        power = norm if j < propagating else abs(norm)
        if not power > 0:
            raise ArithmeticError("unresolved modal flux, refine mesh or change retained modes")
        t[free,j] = v*np.exp(-1j*np.angle(v[np.argmax(abs(v))]))/math.sqrt(power)
    q = np.zeros((len(xy),len(b)),complex)
    q[nodes] = D @ t[free]/b
    E, H = np.empty((2,len(pieces),3,3,len(b)),complex)
    for e,(tri,ids,g,w,curl) in enumerate(pieces):
        et = w @ t[ids]
        E[e,:,:2] = et
        E[e,:,2] = -1j*q[tri]
        h = (b*et + g.T @ q[tri])/(MU*C)
        H[e,:,0], H[e,:,1] = -h[:,1], h[:,0]
        H[e,:,2] = -1j*(curl @ t[ids])/(MU*C)
    extra = {}
    if evanescent_count:
        extra["evanescent"] = dict(
            alpha_nm_inv=(k*b[propagating:].imag).tolist(),
            flux_imag_W=signed[propagating:], eligible=len(decaying),
            E_V_m=guide._pack(E[...,propagating:]), H_A_m=guide._pack(H[...,propagating:]))
    b = b[:propagating].real
    return dict(**s, **extra, frequency_Hz=f, n=n, min_neff=lower, neff=b.tolist(),
                beta_rad_nm=(k*b).tolist(), eligible=len(eligible),
                excluded_by_min_neff=int(np.sum(real & (values.real > 0)))-len(eligible),
                omitted_evanescent=len(decaying)-len(tail),
                nonreal_neff_squared=guide._pack(values[~real]), omitted=len(eligible)-len(b),
                E_V_m=guide._pack(E[...,:propagating]), H_A_m=guide._pack(H[...,:propagating]),
                status="computed" if len(b) else "no_retained_mode")


def _arrays(record, shape):
    size = (len(record["triangles"]),3,3,*shape)
    return [guide._complex(record[key],size) for key in ("E_V_m","H_A_m")]


def synthesize(*, basis, forward_sqrt_W, backward_sqrt_W, dz_nm=0.):
    """Propagate signed components from a common plane, then combine coherently."""
    import numpy as np
    size = (len(basis["neff"]),)
    phase = np.exp(1j*guide._real(dz_nm)*np.asarray(basis["beta_rad_nm"]))
    a = guide._complex(forward_sqrt_W,size)*phase
    b = guide._complex(backward_sqrt_W,size)*phase.conj()
    E,H = _arrays(basis,size)
    e,h = E @ (a+b), H @ (a-b)
    e[:,:,2], h[:,:,2] = E[:,:,2] @ (a-b), H[:,:,2] @ (a+b)
    return dict(vertices_nm=basis["vertices_nm"], triangles=basis["triangles"],
                frequency_Hz=basis["frequency_Hz"], z_nm=basis["z_nm"]+dz_nm,
                E_V_m=guide._pack(e), H_A_m=guide._pack(h))


def _pieces(record,shape):
    import numpy as np
    fields = np.stack(_arrays(record,shape),axis=2) if shape is not None else _traces(record)
    parts = []
    for ids, v in zip(record["triangles"],fields):
        xy = [tuple(record["vertices_nm"][i]) for i in ids]
        if _orient(*xy) < 0:
            xy.reverse()
            v = v[::-1]
        box = [(min(c),max(c)) for c in zip(*xy)]
        parts.append((xy,box,v.reshape(3,-1)))
    return parts


def project(*, field, basis):
    """Register reference planes, integrate forward and backward complex amplitudes."""
    import numpy as np
    if field["frequency_Hz"] != basis["frequency_Hz"]:
        raise ValueError("different frequencies")
    n = len(basis["neff"])
    if not n:
        raise ValueError("empty receiving basis")
    src,dst = _pieces(field,()),_pieces(basis,(n,))
    u,v = np.zeros((2,n),complex)
    common = 0.
    for i,j,poly in _pairs(src,dst):
        for p,q in zip(poly[1:],poly[2:]):
            tri = [poly[0],p,q]
            area = abs(_orient(*tri))/2
            common += area
            m = (area*1.e-18/48)*(1+np.eye(3))
            e,h = _at(src[i],tri).reshape(3,2,3).transpose(1,2,0)
            E,H = _at(dst[j],tri).conj().reshape(3,2,3,n).transpose(1,2,0,3)
            u += e[0] @ m @ H[1]-e[1] @ m @ H[0]
            v += h[1] @ m @ E[0]-h[0] @ m @ E[1]
    return dict(common_nm2=common, forward_sqrt_W=guide._pack(u+v),
                backward_sqrt_W=guide._pack(u-v),
                retained_net_W=float(np.vdot(u+v,u+v).real-np.vdot(u-v,u-v).real))


def _traces(basis):
    import numpy as np
    groups = []
    for record, size in ((basis,len(basis["neff"])),
                         (basis.get("evanescent",{}),len(_alpha(basis)))):
        if size:
            fields = _arrays(dict(record, triangles=basis["triangles"]), (size,))
            groups.append(np.stack(fields,axis=2))
    if not groups:
        raise ValueError("no retained traces")
    return np.concatenate(groups,axis=-1)


def _alpha(basis):
    return basis.get("evanescent",{}).get("alpha_nm_inv",[])


def _flux(e,h,area):
    """Unconjugated Lorentz pairing, affine triangle corner samples."""
    import numpy as np
    m = area*(1.e-18/24)*(1+np.eye(3))
    return e[:,0].T @ m @ h[:,1] - e[:,1].T @ m @ h[:,0]


def _self(basis):
    import numpy as np
    parts = _pieces(basis,None)
    d = np.array([1.]*len(basis["neff"])+
                 [-1j*s for s in basis.get("evanescent",{}).get("flux_imag_W",[])])
    gram = np.zeros((len(d),len(d)),complex)
    area = math.fsum(_orient(*xy)/2 for xy,_,_ in parts)
    for xy,_,v in parts:
        a = _orient(*xy)/2
        e,h = v.reshape(3,2,3,-1).transpose(1,0,2,3)
        gram += _flux(e,h,a)
    return parts,area,d,float(np.max(abs(gram-np.diag(d))))


def _at(piece,tri):
    import numpy as np
    xy,_,a = piece
    return a[0]+np.subtract(tri,xy[0]) @ np.linalg.solve(
        np.subtract(xy[1:],xy[0]), a[1:]-a[0])


def _common(src,dst):
    for i,j,poly in _pairs(src,dst):
        for p,q in zip(poly[1:],poly[2:]):
            tri = [poly[0],p,q]
            yield (abs(_orient(*tri))/2,
                   _at(src[i],tri).reshape(3,2,3,-1),
                   _at(dst[j],tri).reshape(3,2,3,-1))


def _jumps(src,dst,a,b,x,y):
    """Independent strong residuals on the aperture for unit column drives."""
    import numpy as np
    norms = np.zeros((2,a.shape[1]))
    for area,v,w in _common(src,dst):
        # Tangential E sums and H differences. Both H flip on a narrowing step.
        de = v[:,0,:2]@(a+x)-w[:,0,:2]@(b+y)
        dh = v[:,1,:2]@(a-x)-w[:,1,:2]@(y-b)
        for row,field in zip(norms,(de,dh)):
            mid = (field+np.roll(field,1,axis=0))/2
            row += (area*1.e-18/3)*np.sum(abs(mid)**2,axis=(0,1))
    return np.sqrt(norms).tolist()


def _identity(record):
    raw = json.dumps(record,sort_keys=True,allow_nan=False,separators=(",",":")).encode()
    return hashlib.sha256(raw).hexdigest()


def _window(data, aperture):
    """Match fields through a third, independent basis on the intersection."""
    import numpy as np
    src,area,_,_ = _self(aperture)
    common = math.fsum(a for a,_,_ in _common(data[0][0],data[1][0]))
    if not math.isclose(area,common,rel_tol=1.e-10):
        raise ValueError("window must cover the common aperture")
    blocks = []
    rows = len(aperture["neff"])+len(_alpha(aperture))
    for dst,_,d,_ in data:
        coupling = np.zeros((rows,len(d)),complex)
        covered = 0.
        for a,v,w in _common(src,dst):
            covered += a
            coupling += _flux(v[:,0],w[:,1],a)
        if not math.isclose(area,covered,rel_tol=1.e-10):
            raise ValueError("window outside a lead")
        if np.linalg.matrix_rank(coupling) != rows:
            raise ValueError("reduce window basis or add lead modes")
        blocks.append(coupling)
    # H continuity: C(out-in) = 0. Electric trace D(out+in) is in
    # range(C.T), so its projection onto the complementary tests vanishes.
    c = np.hstack(blocks)
    q,_ = np.linalg.qr(c.T,mode="complete")
    tests = q[:,rows:].conj().T * np.concatenate([t[2] for t in data])
    return np.vstack((c,tests)),np.vstack((c,-tests)),common,None


def _matching(data):
    """Return L,R in L outgoing = R incoming, including both reactive inputs."""
    import numpy as np
    small = int(data[0][1] > data[1][1] and
                not math.isclose(data[0][1],data[1][1],rel_tol=1.e-10))
    src,area,d,_ = data[small]
    dst,_,g,_ = data[1-small]
    coupling = np.zeros((len(d),len(g)),complex)
    common = 0.
    for area_piece,v,w in _common(src,dst):
        common += area_piece
        coupling += _flux(v[:,0],w[:,1],area_piece)
    if not math.isclose(common,area,rel_tol=1.e-10):
        raise ValueError("expected nested apertures")
    # Test H continuity against narrow E and E continuity (zero outside
    # aperture) against broad H. Reverse port order for a narrowing step.
    lhs = np.block([[np.diag(d),coupling],[-coupling.T,np.diag(g)]])
    rhs = np.block([[np.diag(d),coupling],[coupling.T,-np.diag(g)]])
    if small:
        order = np.r_[len(d):len(lhs),:len(d)]
        lhs,rhs = lhs[:,order],rhs[:,order]
    return lhs,rhs,common,small


def junction(*, left, right):
    """Match nested PEC apertures. Inputs are modes records, left is at negative z."""
    import numpy as np
    if left["frequency_Hz"] != right["frequency_Hz"]:
        raise ValueError("different frequencies")
    sides = [left,right]
    size = [len(s["neff"]) for s in sides]
    if not sum(size):
        raise ValueError("need at least one propagating input")
    data = [_self(s) for s in sides]
    lhs,r,common,small = _matching(data)
    a,b = np.split(np.eye(sum(size)),[size[0]])
    width = [len(t[2]) for t in data]
    a = np.pad(a,((0,width[0]-len(a)),(0,0)))
    b = np.pad(b,((0,width[1]-len(b)),(0,0)))
    rhs = r @ np.vstack((a,b))
    x = np.linalg.solve(lhs,rhs)
    out = np.split(x,[width[0]])
    jump_e,jump_h = _jumps(data[0][0],data[1][0],a,b,*out)
    scattering = np.vstack([o[:n] for o,n in zip(out,size)])
    return dict(frequency_Hz=left["frequency_Hz"], common_nm2=common,
                area_nm2=[t[1] for t in data], narrow_side=["left","right"][small],
                basis_sha256=[_identity(s) for s in sides],
                common_E_jump_L2_V=jump_e, common_H_jump_L2_A=jump_h,
                channel_counts=size, S=guide._pack(scattering),
                outgoing_left=guide._pack(out[0]), outgoing_right=guide._pack(out[1]),
                flux_gram_error=[t[3] for t in data],
                condition=float(np.linalg.cond(lhs)),
                match_error=float(np.max(abs(lhs@x-rhs))),
                reciprocity_error=float(np.max(abs(scattering-scattering.T))),
                unitarity_error=float(np.max(abs(scattering.conj().T@scattering
                                                  -np.eye(sum(size))))))


def trace(*, basis, side, scattering, incident_sqrt_W, distance_nm=0.):
    """Return the coherent field on one side at nonnegative distance from the step."""
    import numpy as np
    distance = guide._real(distance_nm)
    if side not in ("left","right") or distance < 0 or (
            basis["frequency_Hz"] != scattering["frequency_Hz"]):
        raise ValueError("expected matching frequency, side and nonnegative distance")
    nl,nr = scattering["channel_counts"]
    sign = -1 if side == "left" else 1
    if _identity(basis) != scattering["basis_sha256"][0 if sign == -1 else 1]:
        raise ValueError("different modal basis")
    drive = guide._complex(incident_sqrt_W,(nl+nr,))
    phase = np.exp(1j*distance*np.asarray(basis["beta_rad_nm"]))
    alpha = np.array(_alpha(basis))
    decay = np.exp(-distance*alpha)
    u = np.r_[phase.conj()*(drive[:nl] if sign == -1 else drive[nl:]),
              np.zeros(len(alpha))]
    v = (guide._complex(scattering["outgoing_"+side],(len(u),nl+nr))@drive)*np.r_[phase,decay]
    return _field(basis,basis["z_nm"]+sign*distance,u+v,sign*(v-u))


def _field(basis,z,plus,minus):
    E,H = _traces(basis).transpose(2,0,1,3,4)
    e,h = E@plus,H@minus
    e[:,:,2],h[:,:,2] = E[:,:,2]@minus,H[:,:,2]@plus
    return dict(vertices_nm=basis["vertices_nm"], triangles=basis["triangles"],
                frequency_Hz=basis["frequency_Hz"], z_nm=z,
                E_V_m=guide._pack(e), H_A_m=guide._pack(h))


def cascade(*, sections, lengths_nm, incident_sqrt_W=None, apertures=None,
            radiation=None):
    """Solve a finite chain of PEC steps with uniform interior segments."""
    import numpy as np
    if len(sections) < 2 or len(lengths_nm) != len(sections)-2+int(radiation is not None):
        raise ValueError("give lengths for interior sections and any radiation segment")
    if apertures is None:
        apertures = [None]*(len(sections)-1)
    if len(apertures) != len(sections)-1:
        raise ValueError("supply one aperture per seam")
    lengths = [guide._real(v) for v in lengths_nm]
    if any(v < 0 for v in lengths):
        raise ValueError("negative section length")
    bases = [modes(**q) for q in sections]
    frequency = bases[0]["frequency_Hz"]
    if any(s["frequency_Hz"] != frequency for s in bases):
        raise ValueError("different frequencies")
    nl,nr = [len(s["neff"]) for s in (bases[0],bases[-1])]
    if radiation is not None:
        nr = 0
    if not nl+nr:
        raise ValueError("need at least one propagating input")
    drive = None if incident_sqrt_W is None else guide._complex(incident_sqrt_W,(nl+nr,))
    data = [_self(s) for s in bases]
    # Each seam has two outward waves. An outgoing wave reaches the opposite
    # seam as an incoming wave after a non-growing one-way phase advance.
    offsets = [0]
    sides = []
    for a,b in zip(data,data[1:]):
        lo = offsets[-1]
        mid = lo+len(a[2])
        hi = mid+len(b[2])
        offsets.append(hi)
        sides.append((slice(lo,mid),slice(mid,hi)))
    size = offsets[-1]
    source = np.zeros((size,nl+nr),complex)
    source[:nl] = np.eye(nl+nr)[:nl]
    start = sides[-1][1].start
    source[start:start+nr] = np.eye(nl+nr)[nl:]
    link = np.zeros((size,size),complex)
    for i,(basis,length) in enumerate(zip(bases[1:-1],lengths)):
        wave = np.r_[1j*np.asarray(basis["beta_rad_nm"]),-np.asarray(_alpha(basis))]
        phase = np.diag(np.exp(length*wave))
        p,q = sides[i][1],sides[i+1][0]
        link[p,q] = link[q,p] = phase
    if radiation is not None:
        # Reflect the full trace, including incidence from a cutoff section.
        end = bases[-1]
        d = data[-1][2]
        reflection,diagnostics,evaluate = _termination(end,d,**radiation)
        advance = np.exp(lengths[-1]*np.r_[1j*np.asarray(end["beta_rad_nm"]),
                                            -np.asarray(_alpha(end))])
        link[start:,start:] = advance[:,None]*reflection*advance
    # Assemble the weak equations directly, without inverting local steps.
    matrix,rhs = np.zeros_like(link),np.zeros_like(source)
    seams = []
    for i,(left,right) in enumerate(sides):
        if apertures[i] is None:
            lhs,r,area,small = _matching(data[i:i+2])
            window = None
        else:
            window = modes(**apertures[i])
            if window["frequency_Hz"] != frequency:
                raise ValueError("different aperture frequency")
            lhs,r,area,small = _window(data[i:i+2],window)
        rows = slice(left.start,right.stop)
        matrix[rows] = -r @ link[rows]
        matrix[rows,rows] += lhs
        rhs[rows] = r @ source[rows]
        seams.append(dict(z_nm=math.fsum(lengths[:i]), common_nm2=area,
                          narrow_side=None if window else ["left","right"][small],
                          window_sha256=_identity(window) if window else None))
    out = np.linalg.solve(matrix,rhs)
    inc = source + link @ out
    s = np.vstack((out[:nl],out[start:start+nr]))
    for i,(left,right) in enumerate(sides):
        a,b,x,y = inc[left],inc[right],out[left],out[right]
        je,jh = _jumps(data[i][0],data[i+1][0],a,b,x,y)
        seam = seams[i]
        seam.update(common_E_jump_L2_V=je,common_H_jump_L2_A=jh)
        for key,basis,fwd,rev in (("left",bases[i],a,x),("right",bases[i+1],y,b)):
            port = dict(forward=guide._pack(fwd),backward=guide._pack(rev))
            if drive is not None:
                u,v = fwd @ drive,rev @ drive
                port["field"] = _field(basis,seam["z_nm"],u+v,u-v)
            seam[key] = port
    extra = {}
    balance = np.eye(nl+nr)-s.conj().T@s
    if radiation is not None:
        arrival = advance[:,None]*out[start:]
        returned = reflection@arrival
        gram = evaluate(arrival+returned)
        terminal = dict(z_nm=math.fsum(lengths),forward=guide._pack(arrival),
                        backward=guide._pack(returned),radiated_gram=guide._pack(gram),
                        **diagnostics)
        balance -= gram
        if drive is not None:
            u,v = arrival@drive,returned@drive
            terminal["field"] = _field(end,terminal["z_nm"],u+v,u-v)
            terminal.update(evaluate(u+v))
            m = len(end["neff"])
            flux = (u+v)*(d*(u-v)).conj()
            terminal.update(propagating_net_W=float(flux[:m].real.sum()),
                            evanescent_net_W=float(flux[m:].real.sum()),
                            guide_imag_W=float(flux.imag.sum()))
            power = float(np.vdot(drive,drive).real)
            reflected = float(np.vdot(s@drive,s@drive).real)
            extra.update(incident_W=power,reflected_W=reflected,
                         radiated_W=terminal["radiated_W"],
                         balance_W=power-reflected-terminal["radiated_W"])
        extra["radiation"] = terminal
    return dict(**extra,frequency_Hz=frequency, channel_counts=[nl,nr],
                basis_sha256=[_identity(b) for b in bases],
                mode_counts=[[len(b["neff"]),len(_alpha(b))] for b in bases],
                flux_gram_error=[t[3] for t in data], seams=seams, S=guide._pack(s),
                condition=float(np.linalg.cond(matrix)),
                match_error=float(np.max(abs(matrix@out-rhs))),
                reciprocity_error=float(np.max(abs(s-s.T))),
                unitarity_error=float(np.max(abs(balance))))


def _quadrature(basis, order):
    """Duffy points and area-weighted tangential E traces in SI."""
    import numpy as np
    tri = np.array(basis["vertices_nm"])[basis["triangles"]]*1.e-9
    return _duffy(tri,_traces(basis)[:,:,0,:2],order)


def _duffy(tri,field,order):
    import numpy as np
    if type(order) is not int or order < 2:
        raise ValueError("triangle_order >= 2 required")
    r,w = np.polynomial.legendre.leggauss(order)
    r,w = (r+1)/2,w/2
    u,v = np.meshgrid(r,r)
    b = np.stack([1-u,u*(1-v),u*v],axis=-1).reshape(-1,3)
    det = abs(np.linalg.det(tri[:,1:]-tri[:,:1]))
    weights = np.outer(det,(u*np.outer(w,w)).ravel()).ravel()
    xy = (b@tri).reshape(-1,2)
    values = (b@field.reshape(len(tri),3,-1)).reshape(len(xy),2,-1)
    return xy,weights,values


def _halfspace(frequency,xy,w,e,*,exterior_n,radial_order=12,azimuth_count=32,
               evanescent_limit=4.,triangle_order=3):
    """Half-space flux operator for arbitrary real tangential trace functions."""
    import numpy as np
    if any(type(v) is not int or v < 2 for v in
           (radial_order,azimuth_count,triangle_order)) or azimuth_count%2:
        raise ValueError("orders >= 2 and even azimuth count required")
    limit = guide._real(evanescent_limit,positive=True)
    n = guide._real(exterior_n,positive=True)
    # A global translation cancels from all flux products.
    xy -= xy[0].copy()
    k = 2*math.pi*frequency*n/C
    phi = (2*math.pi/azimuth_count)*np.arange(azimuth_count)
    tm = np.stack([np.cos(phi),np.sin(phi)],axis=1)
    te = tm[:,::-1]*[-1,1]
    x,g = np.polynomial.legendre.leggauss(radial_order)
    # Integrate in u = abs(kz)/k. Jacobian u cancels the grazing TM pole.
    load = np.zeros((e.shape[-1],e.shape[-1]),complex)
    gram = np.zeros_like(load)
    rings = []
    samples = (w[:,None,None]*e).reshape(len(w),-1)
    for near,scale in [(False,1.),(True,limit)]:
        for u,weight in zip((1+x)*scale/2,g*scale/2):
            rho = math.sqrt(1+u**2 if near else 1-u**2)
            q = k*rho*tm
            ft = (np.exp(-1j*(q@xy.T))@samples).reshape(len(q),2,-1)
            spectra = [np.einsum("ad,adm->am",axis,ft) for axis in (te,tm)]
            factor = weight*k*k/(2*math.pi*azimuth_count)
            coeff = [1j*u*u,-1j] if near else [u*u,1.]
            for z,f in zip(coeff,spectra):
                m = f.conj().T@f
                gram += factor*u*m
                load += factor*n/(2*MU*C)*z*m
            if not near:
                rings.append((u,factor*n/(2*MU*C),spectra))

    def evaluate(a):
        if a.ndim == 2:
            return a.conj().T@((load+load.conj().T)/2)@a
        exterior = np.vdot(a,load@a).conjugate()
        far = []
        for u,factor,(s,t) in rings:
            far.append(dict(cos_theta=float(u),TE_W=(factor*u*u*abs(s@a)**2).tolist(),
                            TM_W=(factor*abs(t@a)**2).tolist()))
        rad = math.fsum(sum(row["TE_W"])+sum(row["TM_W"]) for row in far)
        norm = w @ np.sum(abs(e@a)**2,axis=1)
        tail = norm-np.vdot(a,gram@a).real
        return dict(exterior_evanescent_imag_W=float(exterior.imag),radiated_W=rad,
                    angular_bins=far, azimuth_rad=phi.tolist(),
                    truncation=dict(max_transverse_rad_m=k*math.sqrt(1+limit**2),
                                    aperture_E2_V2=float(norm), residual_E2_V2=float(tail),
                                    omitted_power_W=None))

    return load,dict(exterior_n=n,quadrature=dict(radial_order=radial_order,
                     azimuth_count=azimuth_count,evanescent_limit=limit,
                     triangle_order=triangle_order)),evaluate


def _termination(basis,d,*,triangle_order=3,**settings):
    import numpy as np
    load,report,evaluate = _halfspace(basis["frequency_Hz"],*_quadrature(basis,triangle_order),
                                      triangle_order=triangle_order,**settings)
    source = 2*np.diag(d)
    lhs = np.diag(d)+load
    voltage = np.linalg.solve(lhs,source)
    report.update(condition=float(np.linalg.cond(lhs)),
                  match_error=float(np.max(abs(lhs@voltage-source))))
    return voltage-np.eye(len(d)),report,evaluate


def radiate(*, section, exterior_n, incident_sqrt_W, radial_order=12,
            azimuth_count=32, evanescent_limit=4., triangle_order=3):
    """Load a PEC guide flush with an infinite flange by a dielectric half-space."""
    import numpy as np
    basis = modes(**section)
    p = len(basis["neff"])
    if not p:
        raise ValueError("no propagating drive")
    drive = guide._complex(incident_sqrt_W,(p,))
    _,area,d,error = _self(basis)
    reflection,report,evaluate = _termination(basis,d,exterior_n=exterior_n,
            radial_order=radial_order,azimuth_count=azimuth_count,
            evanescent_limit=evanescent_limit,triangle_order=triangle_order)
    reflection = reflection[:,:p]
    out = reflection@drive
    a = out.copy()
    a[:p] += drive
    report.update(evaluate(a))
    report["truncation"].update(omitted_eligible=basis["omitted"],
                                 min_neff=basis["min_neff"],
                                 nonreal_roots=len(basis["nonreal_neff_squared"]),
                                 omitted_evanescent=basis["omitted_evanescent"],
                                 excluded_by_min_neff=basis["excluded_by_min_neff"])
    power = np.vdot(drive,drive).real
    reflected = np.vdot(out[:p],out[:p]).real
    reactive = (d[p:]*abs(out[p:])**2).imag.sum()
    return dict(frequency_Hz=basis["frequency_Hz"], **report, area_nm2=area,
                basis_sha256=_identity(basis), z_nm=basis["z_nm"],
                S=guide._pack(reflection[:p]), outgoing=guide._pack(reflection),
                incident_W=float(power), reflected_W=float(reflected),
                reflected_sqrt_W=guide._pack(out[:p]),
                evanescent_sqrt_W=guide._pack(out[p:]),
                evanescent_alpha_nm_inv=_alpha(basis),
                guide_evanescent_imag_W=float(reactive),
                balance_W=float(power-reflected-report["radiated_W"]),
                flux_gram_error=error,
                reciprocity_error=float(np.max(abs(reflection[:p]-reflection[:p].T))))


def _wall_basis(vertices,faces,axes,order):
    """Edge line integrals in V, with a PEC rim around each opening."""
    import numpy as np
    triangles = [sorted(t) for t in faces]
    mult = Counter(e for t in triangles for e in combinations(t,2))
    edges = {e:i for i,e in enumerate(e for e,m in mult.items() if m == 2)}
    if not edges or max(mult.values()) > 2:
        raise ValueError("refine wall opening or check manifold")
    xy = vertices[:,axes]
    tri = xy[triangles]
    g = np.linalg.solve(tri[:,1:]-tri[:,:1],np.broadcast_to([[-1.,1,0],[-1,0,1]],(len(tri),2,3)))
    field = np.zeros((len(faces),3,2,len(edges)))
    for j,t in enumerate(triangles):
        for a,b in combinations(range(3),2):
            idx = edges.get((t[a],t[b]))
            if idx is not None:
                field[j,a,:,idx] = g[j,:,b]
                field[j,b,:,idx] = -g[j,:,a]
    return edges,_duffy(tri,field,order)


def sidewall(*,mesh,n,frequency_Hz,count,incident_sqrt_W,evanescent_count=0,
             left="zmin",right="zmax",opening=None,radiation=None):
    """Solve a finite edge FEM guide with a flanged opening in one plane."""
    if incident_sqrt_W is None:
        raise ValueError("supply a drive or use wall_operator")
    return _wall(mesh=mesh,n=n,frequency_Hz=frequency_Hz,count=count,
                 incident_sqrt_W=incident_sqrt_W,evanescent_count=evanescent_count,
                 left=left,right=right,opening=opening,radiation=radiation)


def wall_operator(**settings):
    """Reduce a sidewall mesh to its two modal ports and radiation form."""
    return _wall(incident_sqrt_W=None,**settings)


def _wall(*,mesh,n,frequency_Hz,count,incident_sqrt_W,evanescent_count=0,
          left="zmin",right="zmax",opening=None,radiation=None):
    import numpy as np
    from scipy.sparse import coo_matrix, block_diag, csc_matrix
    from scipy.sparse.linalg import splu
    from .tetra_wave import _elements
    mesh = guide.tetra_mesh.validate(mesh)
    groups = mesh["boundaries"]
    vertices = np.array(mesh["vertices_nm"])*1.e-9
    f = guide._real(frequency_Hz,positive=True)
    k = 2*math.pi*f/C
    bases = [modes(mesh=mesh,boundary=name,n=n,frequency_Hz=f,count=count,
                   evanescent_count=evanescent_count) for name in (left,right)]
    if [b["z_nm"] for b in bases] != [fun(v[2] for v in mesh["vertices_nm"])
                                       for fun in (min,max)]:
        raise ValueError("expected left and right at minimum and maximum z")
    channels = [len(b["neff"]) for b in bases]
    reduce = incident_sqrt_W is None
    if not reduce:
        if not sum(channels):
            raise ValueError("no propagating input")
        drive = guide._complex(incident_sqrt_W,(sum(channels),))
    local,volume,mean,curl,mass = _elements(vertices,mesh["tetrahedra"])
    edges,inverse = np.unique(local.reshape(-1,2),axis=0,return_inverse=True)
    index = inverse.reshape(-1,6)
    numbers = {tuple(e):i for i,e in enumerate(edges)}
    exterior = {numbers[e] for faces in groups.values() for t in faces
                for e in combinations(sorted(t),2)}
    interior = sorted(set(range(len(edges)))-exterior)
    eps = np.array([guide._real(n[r],positive=True)**2 for r in mesh["regions"]])
    operator = volume[:,None,None]*(curl@curl.transpose(0,2,1))-k*k*eps[:,None,None]*mass
    rows = np.broadcast_to(index[:,:,None],operator.shape)
    K = coo_matrix((operator.ravel(),(rows.ravel(),rows.transpose(0,2,1).ravel())),
                   shape=(len(edges),)*2).tocsc()
    # Substitute modal voltage coordinates at both ends. Boundary edges
    # around each port and the wall window remain zero.
    entries,ri,ci = [],[],[]
    loads,prop,errors = [],[],[]
    offset = 0
    for basis,p in zip(bases,channels):
        _,_,d,error = _self(basis)
        loads.append(np.diag(d))
        errors.append(error)
        prop.extend(range(offset,offset+p))
        values = _traces(basis)[:,:,0,:2]
        mult = Counter(e for t in basis["triangles"] for e in combinations(sorted(t),2))
        for t,field in zip(basis["triangles"],values):
            for i,j in combinations(sorted(t),2):
                if mult[i,j] != 2:
                    continue
                mult[i,j] = 0
                a,b = (basis["vertex_ids"][q] for q in (i,j))
                voltage = (vertices[b,:2]-vertices[a,:2])@field[t.index(i)]
                entries.extend(voltage.real)
                ri.extend([numbers[a,b]]*len(d))
                ci.extend(range(offset,offset+len(d)))
        offset += len(d)
    side = {}
    wall = []
    if opening is not None:
        if opening not in groups or opening in (left,right) or not isinstance(radiation,dict):
            raise ValueError("supply wall group and radiation settings")
        faces = groups[opening]
        axis = [i for i in (0,1) if np.all(vertices[faces,i] == vertices[:,i].max())]
        if len(axis) != 1:
            raise ValueError("wall must lie on the maximum x or maximum y plane")
        axes = (1,2) if axis[0] == 0 else (2,0)
        order = radiation.get("triangle_order",3)
        wall_edges,samples = _wall_basis(vertices,faces,axes,order)
        wall = [numbers[e] for e in wall_edges]
        load,side,evaluate = _halfspace(f,*samples,**radiation)
        loads.append(load)
        side.update(axes=list(axes),opening=opening)
    elif radiation is not None:
        raise ValueError("missing wall group")
    free = wall+interior
    transform = coo_matrix((entries+[1.]*len(free),(ri+free,ci+list(range(offset,offset+len(free))))),
                         shape=(len(edges),offset+len(free))).tocsc()
    system = (transform.T@K@transform)/(-2j*k*MU*C)+block_diag(
        loads+[csc_matrix((len(interior),len(interior)))],format="csc")
    # Incoming reactive modes require the signed modal admittance too.
    if reduce:
        prop = list(range(offset))
    rhs = np.zeros((system.shape[0],len(prop)),complex)
    rhs[prop] = 2*block_diag(loads[:2]).toarray() if reduce else 2*np.eye(len(prop))
    solution = splu(system.tocsc()).solve(rhs)
    s = solution[prop]-np.eye(len(prop))
    gram = np.zeros_like(s)
    if wall:
        aperture = solution[offset:offset+len(wall)]
        gram = evaluate(aperture)
    if reduce:
        d = block_diag(loads[:2]).toarray()
        flow = (np.eye(offset)+s).conj().T @ d @ (np.eye(offset)-s)
        return dict(bases=bases,full_S=guide._pack(s),full_radiated_gram=guide._pack(gram),
                    radiation=side,flux_gram_error=errors,
                    match_error=float(np.max(abs(system@solution-rhs))),
                    reciprocity_error=float(np.max(abs(d@s-s.T@d))),
                    power_error=float(np.max(abs((flow+flow.conj().T)/2-gram))))
    if wall:
        side.update(evaluate(aperture@drive))
    u = (transform@solution@drive)[index]
    electric = np.einsum("bi,bij->bj",u,mean)
    magnetic = np.einsum("bi,bij->bj",u,curl)/(1j*k*MU*C)
    incident = float(np.vdot(drive,drive).real)
    powers = abs(s@drive)**2
    radiated = side.get("radiated_W",0.)
    return dict(frequency_Hz=f,channel_counts=channels,S=guide._pack(s),
                basis_sha256=[_identity(b) for b in bases],flux_gram_error=errors,
                incident_W=incident,outgoing_W=powers.tolist(),radiated_W=radiated,
                radiation=side,radiated_gram=guide._pack(gram),
                balance_W=incident-float(powers.sum())-radiated,
                center_E_V_m=guide._pack(electric),center_H_A_m=guide._pack(magnetic),
                match_error=float(np.max(abs(system@solution-rhs))),
                reciprocity_error=float(np.max(abs(s-s.T))),
                unitarity_error=float(np.max(abs(s.conj().T@s+gram-np.eye(len(prop))))))


def _segment(spec):
    import numpy as np
    if set(spec) == {"section","length_nm"}:
        basis = modes(**spec["section"])
        length = guide._real(spec["length_nm"])
        if length < 0:
            raise ValueError("negative length")
        wave = np.r_[1j*np.asarray(basis["beta_rad_nm"]),-np.asarray(_alpha(basis))]
        phase = np.diag(np.exp(length*wave))
        zero = np.zeros_like(phase)
        s = np.block([[zero,phase],[phase,zero]])
        return [basis,basis],length,s,np.zeros_like(s),{}
    if set(spec) == {"sidewall"}:
        op = wall_operator(**spec["sidewall"])
    elif set(spec) == {"operator"}:
        op = spec["operator"]
    else:
        raise ValueError("expected a sidewall, operator or uniform section and length_nm")
    left,right = op["bases"]
    length = guide._real(right["z_nm"]-left["z_nm"],positive=True)
    m = sum(len(b["neff"])+len(_alpha(b)) for b in (left,right))
    s,g = [guide._complex(op[key],(m,m)) for key in ("full_S","full_radiated_gram")]
    detail = {k:op[k] for k in ("radiation","match_error","reciprocity_error","power_error")}
    return [left,right],length,s,g,detail


def wall_chain(*,segments,incident_sqrt_W,radiation=None,apertures=None):
    """Connect uniform sections and reduced FEM segments through modal seams."""
    import numpy as np
    from scipy.linalg import block_diag
    if not segments:
        raise ValueError("empty chain")
    if apertures is None:
        apertures = [None]*(len(segments)-1)
    if len(apertures) != len(segments)-1:
        raise ValueError("one aperture per internal seam")
    blocks = [_segment(spec) for spec in segments]
    bases = [b for pair,*_ in blocks for b in pair]
    f = bases[0]["frequency_Hz"]
    if any(b["frequency_Hz"] != f for b in bases):
        raise ValueError("different frequencies")
    data = [_self(b) for b in bases]
    nl = len(bases[0]["neff"])
    nr = len(bases[-1]["neff"]) if radiation is None else 0
    if not nl+nr:
        raise ValueError("need a propagating external input")
    drive = guide._complex(incident_sqrt_W,(nl+nr,))
    offsets = np.cumsum([0]+[len(d[2]) for d in data])
    scatter = block_diag(*(block[2] for block in blocks))
    # Unknowns are waves entering each block. At seams these are outgoing
    # from the junction, whose incident waves are supplied by scatter.
    matrix = np.eye(len(scatter),dtype=complex)
    rhs = np.zeros((len(matrix),nl+nr),complex)
    rhs[:nl,:nl] = np.eye(nl)
    last = offsets[-2]
    rhs[last:last+nr,nl:] = np.eye(nr)
    if radiation is not None:
        reflect,terminal,evaluate = _termination(bases[-1],data[-1][2],**radiation)
        matrix[last:] -= reflect@scatter[last:]
    for i,request in enumerate(apertures):
        j = 2*i+1
        rows = slice(offsets[j],offsets[j+2])
        pair = data[j:j+2]
        if request is None:
            lhs,r,_,_ = _matching(pair)
        else:
            window = modes(**request)
            if window["frequency_Hz"] != f:
                raise ValueError("different aperture frequency")
            lhs,r,_,_ = _window(pair,window)
        matrix[rows,rows] = lhs
        matrix[rows] -= r@scatter[rows]
    inc = np.linalg.solve(matrix,rhs)
    out = scatter@inc
    s = np.vstack([out[:nl],out[last:last+nr]])
    grams = []
    reports = []
    z = 0.
    for i,(_,length,_,g,detail) in enumerate(blocks):
        rows = slice(offsets[2*i],offsets[2*i+2])
        a,b = inc[rows],out[rows]
        gram = a.conj().T@g@a
        grams.append(gram)
        d = np.concatenate([v[2] for v in data[2*i:2*i+2]])
        flow = ((a+b)@drive)*(d*((a-b)@drive)).conj()
        port_power = [float(v.real.sum()) for v in np.split(flow,[len(data[2*i][2])])]
        power = float(np.vdot(drive,gram@drive).real)
        reports.append(dict(**detail,z_nm=[z,z+length],incoming=guide._pack(a),
                            outgoing=guide._pack(b),radiated_gram=guide._pack(gram),
                            radiated_W=power,net_in_W=port_power,
                            balance_W=sum(port_power)-power))
        z += length
    extra = {}
    if radiation is not None:
        voltage = out[last:]+inc[last:]
        grams.append(evaluate(voltage))
        terminal.update(evaluate(voltage@drive))
        terminal.update(z_nm=z,forward=guide._pack(out[last:]),backward=guide._pack(inc[last:]),
                        radiated_gram=guide._pack(grams[-1]))
        extra["radiation"] = terminal
    total = sum(grams)
    incident = float(np.vdot(drive,drive).real)
    powers = abs(s@drive)**2
    radiated = float(np.vdot(drive,total@drive).real)
    return dict(**extra,frequency_Hz=f,channel_counts=[nl,nr],S=guide._pack(s),
                segments=reports,basis_sha256=[_identity(b) for b in bases],
                mode_counts=[[len(b["neff"]),len(_alpha(b))] for b in bases],
                flux_gram_error=[t[3] for t in data],incident_W=incident,
                outgoing_W=powers.tolist(),radiated_W=radiated,radiated_gram=guide._pack(total),
                balance_W=incident-float(powers.sum())-radiated,
                condition=float(np.linalg.cond(matrix)),
                match_error=float(np.max(abs(matrix@inc-rhs))),
                reciprocity_error=float(np.max(abs(s-s.T))),
                unitarity_error=float(np.max(abs(s.conj().T@s+total-np.eye(nl+nr)))))


def wall_example():
    """A synthetic PEC guide, finite lateral opening and open end."""
    mesh = guide.tetra_mesh.box(axes_nm=[[125*i for i in range(7)],[0,100,200,325],
                                        [0,100,200,300,450]],
                               regions=[[["g"]*4 for j in range(3)] for i in range(6)])
    q = dict(mesh=mesh,n={"g":1.5},count=3,frequency_Hz=200e12,evanescent_count=3)
    return dict(segments=[dict(sidewall=dict(q,opening="xmax",radiation=dict(exterior_n=1.))),
                          dict(section=dict(q,boundary="zmax"),length_nm=211)],
                radiation=dict(exterior_n=1.2),incident_sqrt_W=[[1,0]])


def step(*, left, right):
    """Solve both raw section specifications and return the junction coefficients."""
    return junction(left=modes(**left), right=modes(**right))


def example():
    s = guide.example()["sections"][0]
    return dict(mesh=s["mesh"],boundary=s["boundary"],count=2,**s["materials"][0])


if __name__ == "__main__":
    if sys.argv[1:] == ["--wall-chain"]:
        result = wall_chain(**json.load(sys.stdin))
    elif sys.argv[1:] == ["--wall-example"]:
        result = wall_example()
    elif sys.argv[1:] == ["--wall-operator"]:
        result = wall_operator(**json.load(sys.stdin))
    elif sys.argv[1:] == ["--sidewall"]:
        result = sidewall(**json.load(sys.stdin))
    elif sys.argv[1:] == ["--radiate"]:
        result = radiate(**json.load(sys.stdin))
    elif sys.argv[1:] == ["--cascade"]:
        result = cascade(**json.load(sys.stdin))
    elif sys.argv[1:] == ["--junction"]:
        result = step(**json.load(sys.stdin))
    else:
        result = example() if sys.argv[1:] == ["--example"] else modes(**json.load(sys.stdin))
    print(json.dumps(result,allow_nan=False))
