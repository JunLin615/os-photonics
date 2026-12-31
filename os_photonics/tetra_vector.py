"""Mixed Whitney/P1 modes and reciprocal power projection on PEC sections."""
from collections import Counter
from itertools import combinations
import json
import math
import sys

from . import tetra_guide as guide
from .pupil_overlap import _orient, _pairs
from .yee3d import C, MU


def modes(*, mesh, boundary, frequency_Hz, n, count, min_neff=0.):
    """Solve for forward unit-W modes, fields at the three corners of each face."""
    import numpy as np
    from scipy.linalg import eig, solve
    s = guide.section(mesh=mesh, boundary=boundary)
    f = guide._real(frequency_Hz, positive=True)
    lower = guide._real(min_neff)
    if type(count) is not int or count < 1 or lower < 0 or not set(s["regions"]) <= n.keys():
        raise ValueError("supply positive count, nonnegative min_neff and all indices")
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
    b = np.sqrt(values.real[keep])
    t = np.zeros((len(edges),len(b)),complex)
    t[free] = vec[:,keep]
    # Integrated E_i* x H_j = t_i^H op t_j / (Z b_j k_SI²).
    metric = op[sub]/(2*MU*C*(k*1.e9)**2)
    for j in range(len(b)):
        v = t[free,j]
        for i in range(j):
            if abs(b[i]-b[j]) < 1.e-10:
                u = t[free,i]
                v -= u*(u.conj() @ metric @ v)/b[i]
        power = (v.conj() @ metric @ v).real/b[j]
        if not power > 0:
            raise ArithmeticError("unresolved propagating flux, refine mesh or raise min_neff")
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
    return dict(**s, frequency_Hz=f, n=n, min_neff=lower, neff=b.tolist(),
                beta_rad_nm=(k*b).tolist(), eligible=len(eligible),
                nonreal_neff_squared=guide._pack(values[~real]), omitted=len(eligible)-len(b),
                E_V_m=guide._pack(E), H_A_m=guide._pack(H),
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
    fields = np.stack(_arrays(record,shape),axis=2)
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
            def interpolate(piece):
                xy,_,a = piece
                return a[0]+np.subtract(tri,xy[0]) @ np.linalg.solve(
                    np.subtract(xy[1:],xy[0]), a[1:]-a[0])
            e,h = interpolate(src[i]).reshape(3,2,3).transpose(1,2,0)
            E,H = interpolate(dst[j]).conj().reshape(3,2,3,n).transpose(1,2,0,3)
            u += e[0] @ m @ H[1]-e[1] @ m @ H[0]
            v += h[1] @ m @ E[0]-h[0] @ m @ E[1]
    return dict(common_nm2=common, forward_sqrt_W=guide._pack(u+v),
                backward_sqrt_W=guide._pack(u-v),
                retained_net_W=float(np.vdot(u+v,u+v).real-np.vdot(u-v,u-v).real))


def example():
    s = guide.example()["sections"][0]
    return dict(mesh=s["mesh"],boundary=s["boundary"],count=2,**s["materials"][0])


if __name__ == "__main__":
    result = example() if sys.argv[1:] == ["--example"] else modes(**json.load(sys.stdin))
    print(json.dumps(result,allow_nan=False))
