"""Core Joule loss in a finite guide section, using local material integrals."""
import math
from .open_facet import np, _pair_complex


def _section(layer, scale, k, n, sector, modes, start, reverse, offset):
    from .hybrid_facet import _basis
    nx,ny,nz = layer["shape"]
    guide = layer["guide"]
    widths = [*guide["core_nm"],layer["length_nm"]]
    center = guide.get("center_nm",[0,0])
    origin = [c-w/2 for c,w in zip(center,widths)]+[offset]
    pitch = [width/count for width,count in zip(widths,layer["shape"])]
    px,py = layer.get("padding",[0,0])
    origin[0] -= px*pitch[0]
    origin[1] -= py*pitch[1]
    clad = complex(guide["n_clad"],layer.get("k_clad",0))**2
    core = complex(guide["n_core"],layer.get("k_core",0))**2
    full = sector == "both"
    h,u,b,curl = modes
    a = np.linalg.solve(h,start)
    d = np.linalg.solve(h,reverse)
    terms = []
    for axis,count in enumerate((nx+2*px,ny+2*py)):
        terms.append([_basis(n,pitch[axis],scale[axis],k,origin[axis]+(i+.5)*pitch[axis],full)[0]
                      for i in range(count)])
    nodes,weights = np.polynomial.legendre.leggauss(layer.get("nodes",6))
    cells = []
    regions = []
    tail = np.zeros((a.shape[1],a.shape[1]),dtype=complex)
    for j in range(nz):
        nodes_here = []
        for t,w in zip(nodes,weights):
            z = (j+.5+.5*t)*pitch[2]
            f = np.exp(1j*k*b*z)[:,None]*a
            g = np.exp(1j*k*b*(widths[2]-z))[:,None]*d
            ux,uy = np.vsplit(u @ (f-g),2)
            nodes_here.append((w*k*pitch[2]/2,ux,uy,curl @ (h @ (f+g))))
        if clad.imag:
            # Whole-plane Hermite products integrate to the identity.
            tail += sum(weight*(clad.imag*(ux.conj().T @ ux + uy.conj().T @ uy)
                        -(1/clad).imag*(ez.conj().T @ ez)) for weight,ux,uy,ez in nodes_here)
        for iy,y in enumerate(terms[1]):
            for ix,x in enumerate(terms[0]):
                inside = px <= ix < px+nx and py <= iy < py+ny
                regions.append("core" if inside else "clad")
                eps = core if inside else clad
                if full:
                    xx = yy = zz = np.kron(x,y)
                else:
                    i = int(sector == "Ex")
                    xx,yy = np.kron(x[i],y[i]),np.kron(x[1-i],y[1-i])
                    zz = np.kron(x[i],y[1-i])
                def integral(material):
                    return sum(weight*(material.imag*(ux.conj().T @ xx @ ux + uy.conj().T @ yy @ uy)
                                   -(1/material).imag*(ez.conj().T @ zz @ ez))
                           for weight,ux,uy,ez in nodes_here)
                gram = integral(eps)
                if clad.imag:
                    tail -= integral(clad) if inside else gram
                cells.append([list(map(_pair_complex,row)) for row in gram])
    return dict(shape=[nx+2*px,ny+2*py,nz],origin_nm=origin,spacing_nm=pitch,absorption=cells,
                regions=regions,outside=[list(map(_pair_complex,row)) for row in tail],k_clad=layer.get("k_clad",0))


def grid(trial, incident_sqrt_W, *, index, heat_fraction):
    """Return x-fast integrated watts for an aligned local grid in metres."""
    from .hybrid_facet import drive
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (type(heat_fraction) not in (float,int) or not 0 <= heat_fraction <= 1
            or type(index) is not int or not 0 <= index < len(trial.get("volumes",[]))
            or trial["volumes"][index] is None):
        raise ValueError("select a sampled layer and supply heat_fraction in [0,1]")
    reference = drive(trial,incident_sqrt_W)["absorbed_W"][index]
    data = trial["volumes"][index]
    a = np.array([complex(*z) for z in incident_sqrt_W])
    loss = [float(np.vdot(a,np.array([[complex(*v) for v in row] for row in matrix]) @ a).real)
            for matrix in data["absorption"]]
    heat = [heat_fraction*x for x in loss]
    volume = math.prod(v*1e-9 for v in data["spacing_nm"])
    grid = dict(frame="bench",shape=data["shape"],origin_m=[v*1e-9 for v in data["origin_nm"]],
                spacing_m=[v*1e-9 for v in data["spacing_nm"]],
                generation_W_m3=[x/volume for x in heat])
    regions = data.get("regions", ["core"]*len(loss))
    by_region = {r:math.fsum(x for x,t in zip(loss,regions) if t==r) for r in ("core","clad")}
    outside = 0.
    if "outside" in data:
        matrix = np.array([[complex(*v) for v in row] for row in data["outside"]])
        outside = float(np.vdot(a,matrix @ a).real)
    return dict(status="computed",outside_W=outside,regions=regions,region_W=by_region,
                finite_cladding_loss=bool(data.get("k_clad",0)),absorbed_W=loss,heat_W=heat,flux_loss_W=reference,
                quadrature_delta_W=sum(loss)+outside-reference,grid=grid)
