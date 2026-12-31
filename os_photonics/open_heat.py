"""Finite lossy environment and receiver with a shared steady heat network."""
import json
import sys
from . import open3d
from .open3d import _number, _complex, np


def _network(count,bath_W_K,links,backend):
    bath = np.array(list(map(_number,bath_W_K)),dtype=float)
    if len(bath)!=count or min(bath)<0:
        raise ValueError("one nonnegative bath conductance per cell required")
    if backend=="fft":
        from scipy.sparse import diags
        matrix = diags(bath,format="lil")
    else:
        matrix = np.diag(bath)
    anchored = set(np.flatnonzero(bath))
    graph = [set() for _ in bath]
    for i,j,g in links:
        if (any(type(k) is not int or not 0<=k<count for k in (i,j))
                or i==j or _number(g)<=0):
            raise ValueError("require two distinct cell indices and positive conductance")
        graph[i].add(j)
        graph[j].add(i)
        matrix[i,i] += g
        matrix[j,j] += g
        matrix[i,j] -= g
        matrix[j,i] -= g
    queue = list(anchored)
    while queue:
        new = graph[queue.pop()]-anchored
        anchored.update(new)
        queue.extend(new)
    if len(anchored)!=count:
        raise ValueError("every thermal component must connect to the bath")
    if backend=="fft":
        from scipy.sparse.linalg import factorized
        matrix = matrix.tocsc()
        return bath,matrix,factorized(matrix)
    return bath,matrix,lambda heat: np.linalg.solve(matrix,heat)


def _line(source,pitch,ijk,delta,receiver_start,normal,backend,columns,*,irradiance_W_m2,n,dn_dK,**model):
    if (_number(irradiance_W_m2)<=0 or len(n)!=len(ijk) or len(dn_dK)!=len(ijk)
            or set(model)-{"wavelength_nm","direction","polarization","rays","nodes","rtol","probes",
                           "linear_rtol","max_iterations"}):
        raise ValueError("invalid line, irradiance or per-cell optical data")
    cells = []
    for pos,base,slope,dt in zip(ijk,n,dn_dK,delta):
        z = _complex(base)
        if z.real<=0 or z.imag<0:
            raise ValueError("require passive material at bath temperature")
        z += _complex(slope)*float(dt)
        cells.append(dict(ijk=pos,n=[z.real,z.imag]))
    receiver = None
    if receiver_start is not None:
        receiver = dict(cells=cells[receiver_start:],normal=normal,irradiance_W_m2=irradiance_W_m2)
        if columns:
            receiver["columns"] = True
    result = open3d.solve(source=source,pitch_nm=pitch,cells=cells[:receiver_start],
                          receiver=receiver,backend=backend,**model)
    if result["status"]=="missing_dependency":
        return result,None
    factor = irradiance_W_m2*1e-18
    return result,np.array(result["fine"]["cell_absorption_nm2"])*factor


def solve(*,source,pitch_nm,ijk,lines,bath_K,bath_W_K,links,valid_K,tolerance_K,
          max_iterations=20,relaxation=1,receiver_start=None,normal=(0,0,1),
          backend="dense",columns=False):
    """Recompute the joint optical field at each trial temperature."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if backend not in ("dense","fft") or type(columns) is not bool or (columns and receiver_start is None):
        raise ValueError("check backend and receiver column request")
    count = len(ijk)
    lo,hi = map(_number,valid_K)
    if (not lines or not 1<=count<=(open3d.FFT_CELLS if backend=="fft" else 128) or not 0<lo<=_number(bath_K)<=hi
            or _number(tolerance_K)<=0 or not 0<_number(relaxation)<=1
            or type(max_iterations) is not int or max_iterations<1
            or (receiver_start is not None and
                (type(receiver_start) is not int or not 0<receiver_start<count))):
        raise ValueError("check geometry, receiver partition, temperatures and iteration settings")
    try:
        bath,matrix,thermal_solve = _network(count,bath_W_K,links,backend)
    except ImportError:
        if backend=="fft":
            return dict(status="missing_dependency",package="scipy")
        raise
    history = []
    delta = np.zeros(count)
    for iteration in range(max_iterations):
        if np.any((bath_K+delta<lo)|(bath_K+delta>hi)):
            raise ValueError("outside optical temperature domain")
        results,powers = zip(*(_line(source,pitch_nm,ijk,delta,receiver_start,normal,backend,columns,**line)
                               for line in lines))
        for r in results:
            if r["status"]=="missing_dependency":
                return r
        heat = np.sum(powers,axis=0)
        target = thermal_solve(heat)
        if not np.all(np.isfinite(target)):
            raise ValueError("nonfinite network solution")
        residual = float(np.max(abs(target-delta)))
        optical = all(r["status"]=="within_tolerance" for r in results)
        history.append(dict(temperature_K=(bath_K+delta).tolist(),cell_W=heat.tolist(),
                            residual_K=residual,optical_resolved=optical))
        if residual<=tolerance_K or iteration+1==max_iterations:
            break
        delta += relaxation*(target-delta)
    valid = bool(np.all((lo<=bath_K+target)&(bath_K+target<=hi)))
    thermal = valid and residual<=tolerance_K
    result = dict(schema="os-photonics/open-heat/1",source=source,ijk=ijk,history=history,
                  status="within_tolerance" if thermal and optical else "unresolved",
                  thermal_resolved=thermal,target_in_domain=valid,grid_refinement_verified=False,
                  temperature_K=(bath_K+delta).tolist(),target_K=(bath_K+target).tolist(),
                  bath_W=(bath*delta).tolist(),residual_W=(matrix@delta-heat).tolist(),
                  line_cell_W=[p.tolist() for p in powers],optics=list(results))
    if columns:
        result["column_ijk"] = results[0]["column_ijk"]
        for name in ("received_W","one_way_W"):
            key = "column_"+name
            result[key] = np.sum([r["fine"]["detection"][key] for r in results],axis=0).tolist()
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
