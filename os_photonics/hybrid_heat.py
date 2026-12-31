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
    eps = complex(guide["n_core"],layer.get("k_core",0))**2
    full = sector == "both"
    h,u,b,curl = modes
    a = np.linalg.solve(h,start)
    d = np.linalg.solve(h,reverse)
    terms = []
    for axis,count in enumerate((nx,ny)):
        terms.append([_basis(n,pitch[axis],scale[axis],k,origin[axis]+(i+.5)*pitch[axis],full)[0]
                      for i in range(count)])
    nodes,weights = np.polynomial.legendre.leggauss(layer.get("nodes",6))
    cells = []
    for j in range(nz):
        nodes_here = []
        for t,w in zip(nodes,weights):
            z = (j+.5+.5*t)*pitch[2]
            f = np.exp(1j*k*b*z)[:,None]*a
            g = np.exp(1j*k*b*(widths[2]-z))[:,None]*d
            ux,uy = np.vsplit(u @ (f-g),2)
            nodes_here.append((w*k*pitch[2]/2,ux,uy,curl @ (h @ (f+g))))
        for y in terms[1]:
            for x in terms[0]:
                if full:
                    xx = yy = zz = np.kron(x,y)
                else:
                    i = int(sector == "Ex")
                    xx,yy = np.kron(x[i],y[i]),np.kron(x[1-i],y[1-i])
                    zz = np.kron(x[i],y[1-i])
                gram = sum(weight*(eps.imag*(ux.conj().T @ xx @ ux + uy.conj().T @ yy @ uy)
                                   -(1/eps).imag*(ez.conj().T @ zz @ ez))
                           for weight,ux,uy,ez in nodes_here)
                cells.append([list(map(_pair_complex,row)) for row in gram])
    return dict(shape=layer["shape"],origin_nm=origin,spacing_nm=pitch,absorption=cells)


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
    return dict(status="computed",absorbed_W=loss,heat_W=heat,flux_loss_W=reference,
                quadrature_delta_W=sum(loss)-reference,grid=grid)
