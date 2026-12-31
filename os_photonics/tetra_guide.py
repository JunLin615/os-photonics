"""Forward scalar guide modes on planar end groups of tetrahedral meshes."""
from itertools import combinations
import json
import math
import sys

from . import tetra_mesh
from .pupil_overlap import _orient, _pairs

C = 299792458.


def _real(x, *, positive=False):
    if type(x) not in (int, float) or not math.isfinite(x) or (positive and x <= 0):
        raise ValueError("expected a finite scalar in range")
    return float(x)


def _complex(rows, shape):
    import numpy as np
    a = np.asarray(rows)
    if a.shape != (*shape, 2) or a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError("expected complex pairs of matching shape")
    return a @ [1, 1j]


def _pack(a):
    import numpy as np
    return np.stack([a.real, a.imag], axis=-1).tolist()


def section(*, mesh, boundary):
    """Extract the material on the interior side of one horizontal face group."""
    mesh = tetra_mesh.validate(mesh)
    if boundary not in mesh["boundaries"]:
        raise ValueError("unknown end group")
    faces = mesh["boundaries"][boundary]
    ids = sorted({i for face in faces for i in face})
    xyz = [mesh["vertices_nm"][i] for i in ids]
    if len({p[2] for p in xyz}) != 1:
        raise ValueError("expected a constant-z section")
    index = {i: j for j, i in enumerate(ids)}
    owner = {tuple(sorted(f)): r for cell, r in zip(mesh["tetrahedra"], mesh["regions"])
             for f in combinations(cell, 3)}
    return dict(vertices_nm=[p[:2] for p in xyz], vertex_ids=ids, z_nm=xyz[0][2],
                triangles=[[index[i] for i in f] for f in faces],
                regions=[owner[tuple(sorted(f))] for f in faces])


def modes(*, mesh, boundary, frequency_Hz, n, count, min_neff=0., dn_dHz=None):
    """Solve the real scalar P1 pencil with zero trace and unit L2 modes."""
    import numpy as np
    from scipy.linalg import eigh
    s = section(mesh=mesh, boundary=boundary)
    freq = _real(frequency_Hz, positive=True)
    cutoff = _real(min_neff)
    if type(count) is not int or count < 1 or cutoff < 0:
        raise ValueError("expected positive count and nonnegative min_neff")
    k = 2*math.pi*freq*1.e-9/C
    labels = set(s["regions"])
    if not labels <= n.keys() or (dn_dHz is not None and not labels <= dn_dHz.keys()):
        raise ValueError("missing refractive index or derivative")
    xyz = np.array(s["vertices_nm"])
    size = len(xyz)
    mass, op, slope = np.zeros((3, size, size))
    edges = {}
    for t, label in zip(s["triangles"], s["regions"]):
        for a, b in combinations(sorted(t), 2):
            edges[a,b] = edges.get((a,b), 0)+1
        v = xyz[t]
        d = v[1:]-v[0]
        area = abs(np.linalg.det(d))/2
        grad = np.linalg.solve(d, [[-1,1,0],[-1,0,1]])
        local = area*(1.+np.eye(3))/12
        idx = _real(n[label], positive=True)
        ng = idx if dn_dHz is None else idx+freq*_real(dn_dHz[label])
        ii = np.ix_(t,t)
        mass[ii] += local
        op[ii] += idx**2*local - area*(grad.T @ grad)/k**2
        slope[ii] += idx*ng*local
    if max(edges.values()) > 2:
        raise ValueError("non-manifold section")
    rim = {v for e, m in edges.items() if m == 1 for v in e}
    free = sorted(set(range(size))-rim)
    if not free:
        raise ValueError("refine section to resolve interior degrees of freedom")
    sub = np.ix_(free, free)
    w, u = eigh(op[sub], mass[sub])
    use = np.flatnonzero(w > cutoff**2)[::-1]
    keep = use[:count]
    neff = np.sqrt(w[keep])
    phi = np.zeros((size, len(keep)))
    phi[free] = u[:,keep]
    # Fix the otherwise arbitrary sign in the local modal basis.
    for column in phi.T:
        if column[np.argmax(abs(column))] < 0:
            column *= -1
    group = np.sum(phi*(slope @ phi), axis=0)/neff
    return dict(**s, frequency_Hz=freq, neff=neff.tolist(), group_index=group.tolist(),
                beta_rad_nm=(neff*k).tolist(), field_nm_inv=_pack(phi),
                eligible=len(use), omitted=len(use)-len(keep), min_neff=cutoff,
                status="computed" if len(keep) else "no_retained_mode")


def _pieces(s):
    import numpy as np
    p = s["vertices_nm"]
    fields = _complex(s["field_nm_inv"], (len(p), len(s["neff"])))
    pieces = []
    for face in s["triangles"]:
        ids = list(face)
        xy = [tuple(p[i]) for i in ids]
        if _orient(*xy) < 0:
            xy.reverse()
            ids.reverse()
        box = [(min(line), max(line)) for line in zip(*xy)]
        f = fields[ids]
        gradient = np.linalg.solve(np.subtract(xy[1:], xy[0]), f[1:]-f[0])
        pieces.append((xy, box, (f[0], gradient)))
    return pieces


def overlap(*, left, right):
    """Right-adjoint times left, integrating both affine fields on intersections."""
    import numpy as np
    if left["frequency_Hz"] != right["frequency_Hz"]:
        raise ValueError("mode transfer requires equal frequency")
    src, dst = _pieces(left), _pieces(right)
    matrix = np.zeros((len(right["neff"]), len(left["neff"])), dtype=complex)
    common = 0.
    for i,j,poly in _pairs(src, dst):
        for b,c in zip(poly[1:], poly[2:]):
            tri = [poly[0], b, c]
            area = abs(_orient(*tri))/2
            common += area
            def value(piece):
                xy, _, (base, gradient) = piece
                return base+np.subtract(tri, xy[0]) @ gradient
            u, v = value(src[i]), value(dst[j])
            matrix += area/12 * v.conj().T @ (u + u.sum(axis=0))
    sv = np.linalg.svd(matrix, compute_uv=False)
    return dict(matrix=_pack(matrix), singular_values=sv.tolist(), common_nm2=common,
                input_modes=matrix.shape[1], output_modes=matrix.shape[0])


def _segments(events):
    """Coherently combine overlapping half-open constant packets."""
    edges = sorted({t for a,b,_ in events for t in (a,b)})
    for a,b in zip(edges,edges[1:]):
        active = [v for start,stop,v in events if start <= a and b <= stop]
        if active:
            yield a,b,sum(active)


def _energy(events):
    import numpy as np
    return math.fsum((b-a)*np.vdot(v,v).real for a,b,v in events)


def _fly(events, basis, length):
    import numpy as np
    delays = np.array(basis["group_index"])*length*1.e-9/C
    if (delays < 0).any():
        raise ValueError("negative group delay outside envelope model")
    phase = np.exp(1j*length*np.array(basis["beta_rad_nm"]))
    packets = []
    for a,b,u in events:
        for i,dt in enumerate(delays.tolist()):
            if u[i] != 0:
                if a+dt >= b+dt:
                    raise ValueError("pulse width unresolved on this time axis")
                v = np.zeros_like(u)
                v[i] = u[i]*phase[i]
                packets.append((a+dt,b+dt,v))
    return list(_segments(packets)), delays.tolist()


def _line(sections, tables, line):
    import numpy as np
    freq = _real(line["frequency_Hz"], positive=True)
    start = _real(line["start_s"])
    stop = start+_real(line["duration_s"], positive=True)
    if not math.isfinite(stop) or stop <= start:
        raise ValueError("invalid pulse interval")
    wave = line["incident_sqrt_W"]
    if not wave:
        raise ValueError("supply launch coefficients")
    u = _complex(wave,(len(wave),))
    events = [(start,stop,u)]
    info = dict(frequency_Hz=freq, input_J=_energy(events), stages=[], output_J=0.,
                excluded_J=0., unmatched_J=0., packets=[])
    for j,(s,table) in enumerate(zip(sections,tables)):
        if freq not in table:
            info.update(status="missing_frequency", section=j, excluded_J=_energy(events))
            break
        basis = modes(mesh=s["mesh"], boundary=s["boundary"], count=s["count"],
                      min_neff=s.get("min_neff",0.), **table[freq])
        step = dict(neff=basis["neff"], eligible=basis["eligible"], omitted=basis["omitted"])
        info["stages"].append(step)
        size = len(basis["neff"])
        if not size:
            info.update(status="no_retained_mode", section=j, excluded_J=_energy(events))
            break
        if not j:
            if size != len(u):
                raise ValueError("launch must match the retained input basis")
        else:
            joint = overlap(left=previous, right=basis)
            transfer = _complex(joint["matrix"], (size,len(previous["neff"])))
            before = _energy(events)
            events = [(a,b,transfer@v) for a,b,v in events]
            step.update(joint=joint, unmatched_J=before-_energy(events))
            info["unmatched_J"] += step["unmatched_J"]
        events, step["delay_s"] = _fly(events,basis,s["length_nm"])
        step["output_J"] = _energy(events)
        previous = basis
    else:
        r = _complex(line["receiver"], (size,))
        if np.vdot(r,r).real > 1.+1.e-12:
            raise ValueError("receiver must be contractive")
        info.update(status="computed", output_J=_energy(events))
        for a,b,v in events:
            z = np.vdot(r,v)
            info["packets"].append(dict(start_s=a,stop_s=b,waves_sqrt_W=_pack(v),
                                        received_sqrt_W=[float(z.real),float(z.imag)]))
    info["residual_J"] = info["input_J"]-info["excluded_J"]-info["unmatched_J"]-info["output_J"]
    return info


def _gate(lines, gate):
    import numpy as np
    a,b = map(_real, gate)
    if a >= b:
        raise ValueError("empty gate")
    events = []
    for row in lines:
        for p in row["packets"]:
            lo,hi = max(a,p["start_s"]), min(b,p["stop_s"])
            if hi > lo:
                events.append((lo,hi,row["frequency_Hz"],complex(*p["received_sqrt_W"])))
    dc = math.fsum((hi-lo)*abs(z)**2 for lo,hi,_,z in events)
    cross = []
    for (lo,hi,f,u),(start,stop,g,v) in combinations(events,2):
        x,y = max(lo,start), min(hi,stop)
        if y > x:
            phase = np.exp(-1j*math.pi*(f-g)*(x+y))
            cross.append(2*(y-x)*np.sinc((f-g)*(y-x))*(u*v.conjugate()*phase).real)
    beat = math.fsum(cross)
    return dict(gate_s=[a,b], incoherent_J=dc, beat_J=beat, received_J=dc+beat)


def solve(*, sections, lines, gates_s):
    """Transfer one rectangular envelope per frequency down a series of guides."""
    if not sections or not lines:
        raise ValueError("supply sections and source lines")
    tables = []
    for s in sections:
        if _real(s["length_nm"]) < 0:
            raise ValueError("negative guide length")
        table = {_real(r["frequency_Hz"],positive=True):r for r in s["materials"]}
        if len(table) != len(s["materials"]):
            raise ValueError("duplicate material frequency")
        tables.append(table)
    if len({line["frequency_Hz"] for line in lines}) != len(lines):
        raise ValueError("use a single coherent input vector per frequency")
    records = [_line(sections,tables,line) for line in lines]
    complete = all(row["status"] == "computed" for row in records)
    return dict(status="computed" if complete else "partial", lines=records,
                covered_gates=[_gate(records,gate) for gate in gates_s])


def example():
    axis = list(range(0,2001,400))
    mesh = tetra_mesh.box(axes_nm=[axis,axis,[0,100]],
                          regions=[[["glass"] for _ in axis[1:]] for _ in axis[1:]])
    freqs = [200.e12,200.01e12]
    materials = [dict(frequency_Hz=f,n=dict(glass=1.5)) for f in freqs]
    piece = dict(mesh=mesh,boundary="zmin",materials=materials,count=1,length_nm=14000)
    lines = [dict(frequency_Hz=f,start_s=0.,duration_s=70.e-12,
                  incident_sqrt_W=[[1.,0.]],receiver=[[1.,0.]]) for f in freqs]
    return dict(sections=[piece,dict(piece,boundary="zmax")],lines=lines,
                gates_s=[[0.,25.e-12],[25.e-12,80.e-12]])


if __name__ == "__main__":
    result = example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin))
    print(json.dumps(result,allow_nan=False))
