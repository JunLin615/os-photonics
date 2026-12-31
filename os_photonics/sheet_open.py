"""Galerkin currents on a finite rectangular mesh in a transparent host."""
import json
import sys
from math import pi

from .aperture_path import _basis
from .finite_aperture import _number, _pair


def solve(*,source,kind,frame,wavelength_nm,n,pitch_nm,impedance_ohm,heat_fraction,
          waves,radial_nodes,azimuth_nodes,evanescent_limit):
    """Return peak tangential current coefficients and integrated cell loss."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",package="numpy")
    u,v,_ = _basis(frame)
    dx,dy = pitch_nm
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured","fitted")
            or not all(_number(x) and x>0 for x in (wavelength_nm,n,dx,dy,evanescent_limit))
            or type(radial_nodes)!=int or radial_nodes<1 or type(azimuth_nodes)!=int
            or azimuth_nodes<4 or azimuth_nodes%2 or not waves
            or not _number(heat_fraction) or not 0<=heat_fraction<=1):
        raise ValueError("require positive mesh and quadrature, even azimuth count and sourced material")
    ny,nx = len(impedance_ohm),len(impedance_ohm[0])
    if min(ny,nx)<2 or any(len(row)!=nx for row in impedance_ohm):
        raise ValueError("supply a rectangular mesh with interior nodes")
    active = [(j,i) for j in range(1,ny) for i in range(1,nx)
              if all(impedance_ohm[y][x] is not None for x in (i-1,i) for y in (j-1,j))]
    if not active:
        raise ValueError("refine mesh to give at least one supported interior node")
    nodes = {key:k for k,key in enumerate(active)}
    count = len(nodes)
    mass = np.kron([[2,1],[1,2]],[[2,1],[1,2]])*(dx*dy/36)
    local = np.zeros((count,count),complex)
    elements = []
    for j,row in enumerate(impedance_ohm):
        for i,z in enumerate(row):
            if z is None:
                continue
            if not _pair(z) or z[0]<0 or not abs(complex(*z)):
                raise ValueError("give nonzero passive sheet impedance pairs or null holes")
            ids = [nodes.get((j+y,i+x)) for y in (0,1) for x in (0,1)]
            valid = [a for a,k in enumerate(ids) if k is not None]
            if not valid:
                raise ValueError("refine mesh, conducting cell has no current basis")
            indices = [ids[a] for a in valid]
            block = mass[np.ix_(valid,valid)]*complex(*z)
            local[np.ix_(indices,indices)] += block
            elements.append((j,i,indices,block))

    # Fourier transform of each bilinear hat. Wave vectors are normalized by k.
    k = 2*pi*n/wavelength_nm
    positions = np.array([(i*dx,j*dy) for j,i in active])
    def transform(xy):
        shape = np.prod(np.sinc(xy*pitch_nm*k/(2*pi))**2,axis=1)
        return dx*dy*shape[:,None]*np.exp(-1j*k*(xy@positions.T))

    drive = np.zeros((count,2),complex)
    for wave in waves:
        xy = wave["k_uv"]
        e = wave["E_uv_V_m"]
        if (set(wave)!={"k_uv","E_uv_V_m","side"} or wave["side"] not in ("front","back")
                or not _pair(xy) or sum(t*t for t in xy)>=1 or len(e)!=2 or not all(map(_pair,e))):
            raise ValueError("supply propagating plane waves referenced at the mesh origin")
        drive += transform(np.array([xy])).conj().T*np.array([complex(*p) for p in e])

    # Substitute q=sqrt(1-rho²) on the propagating disk, q=i s outside.
    # This cancels the light-line singularity in rho d rho / q.
    roots,weights = np.polynomial.legendre.leggauss(radial_nodes)
    phi = np.arange(azimuth_nodes)*(2*pi/azimuth_nodes)
    directions = np.stack((np.cos(phi),np.sin(phi)),axis=1)
    def radiation(limit,evanescent):
        matrix = np.zeros((count,2,count,2),complex)
        for t,weight in zip((roots+1)*limit/2,weights*limit/2):
            xy = directions*np.sqrt(1+t*t if evanescent else 1-t*t)
            basis = transform(xy)
            for a in range(2):
                for b in range(2):
                    projection = (a==b)-xy[:,a]*xy[:,b]
                    matrix[:,a,:,b] += weight*(basis.conj().T@(projection[:,None]*basis))
        factor = (376.730313/n)/2*(k/(2*pi))**2*(2*pi/azimuth_nodes)
        return matrix.reshape(2*count,2*count)*factor*(-1j if evanescent else 1)

    real = radiation(1,False)
    operator = np.kron(local,np.eye(2))+real+radiation(evanescent_limit,True)
    current = np.linalg.solve(operator,drive.ravel())
    amps = current.reshape(count,2)
    loss = np.zeros((ny,nx))
    points = []
    watts = []
    for j,i,indices,block in elements:
        a = amps[indices]
        loss[j,i] = .5e-18*np.vdot(a,block.real@a).real
        watts.append(float(loss[j,i]*heat_fraction))
        points.append([(o+(i+.5)*dx*x+(j+.5)*dy*y)*1e-9 for o,x,y in zip(frame["origin_nm"],u,v)])
    absorbed = float(loss.sum())
    scattered = float(.5e-18*np.vdot(current,real@current).real)
    extracted = float(.5e-18*np.vdot(current,drive.ravel()).real)
    edges = [[d*x*1e-9 for x in axis] for axis,d in ((u,dx),(v,dy))]
    return dict(status="computed",source=source,kind=kind,frame=frame,wavelength_nm=wavelength_nm,n=n,
                pitch_nm=pitch_nm,active_ji=active,current_A_m=np.stack((amps.real,amps.imag),axis=-1).tolist(),
                absorbed_W=absorbed,cell_absorbed_W=loss.tolist(),scattered_W=scattered,
                extracted_W=extracted,balance_W=extracted-absorbed-scattered,
                residual_V_m=float(np.linalg.norm(operator@current-drive.ravel())/(dx*dy)),
                heat=dict(frame="bench",source=source,points_m=points,cell_edges_m=edges,
                          power_W=watts,total_W=sum(watts)))


def refine(*,request,factor,quadrature,tolerance_W):
    """Vary quadrature, evanescent cutoff and mesh separately at the same footprint."""
    if type(factor)!=int or factor<2 or not _number(tolerance_W) or tolerance_W<0:
        raise ValueError("use integer spatial refinement >=2 and nonnegative tolerance in watts")
    keys = {"radial_nodes","azimuth_nodes","evanescent_limit"}
    if set(quadrature)!=keys or any(quadrature[k]<=request[k] for k in keys):
        raise ValueError("increase radial and azimuthal counts and the evanescent cutoff")
    coarse = solve(**request)
    if coarse["status"]=="missing_dependency":
        return coarse
    import numpy as np
    angular = solve(**dict(request,**dict(quadrature,evanescent_limit=request["evanescent_limit"])))
    extended = solve(**dict(request,**quadrature))
    finer = [[z for z in row for _ in range(factor)]
             for row in request["impedance_ohm"] for _ in range(factor)]
    fine = solve(**dict(request,**quadrature,impedance_ohm=finer,
                        pitch_nm=[x/factor for x in request["pitch_nm"]]))
    ny,nx = np.shape(coarse["cell_absorbed_W"])
    combined = np.asarray(fine["cell_absorbed_W"]).reshape(ny,factor,nx,factor).sum(axis=(1,3))
    changes = {}
    for name,a,b in (("quadrature",coarse,angular),("cutoff",angular,extended),("mesh",extended,fine)):
        loss = combined if b is fine else np.asarray(b["cell_absorbed_W"])
        changes[name] = dict(cell_l1_W=float(abs(loss-a["cell_absorbed_W"]).sum()),
                             scattered_change_W=b["scattered_W"]-a["scattered_W"],
                             extracted_change_W=b["extracted_W"]-a["extracted_W"])
    ok = all(max(map(abs,item.values()))<=tolerance_W for item in changes.values())
    if not ok:
        fine["heat"] = None
    return dict(status="within_tolerance" if ok else "unresolved",changes=changes,fine=fine,
                quadrature=quadrature,factor=factor,tolerance_W=tolerance_W)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
