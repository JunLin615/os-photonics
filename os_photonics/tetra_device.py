"""Coherent current drives and local thermal feedback on a conforming material mesh."""
import math


def _positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def _axis(axis):
    if (not axis or not all(map(_positive, axis))
            or any(a >= b for a,b in zip(axis, axis[1:]))):
        raise ValueError("material axes must be positive and strictly increasing")


def _weights(axis, x):
    from bisect import bisect_left
    if not axis[0] <= x <= axis[-1]:
        raise ValueError(f"{x} outside material table [{axis[0]}, {axis[-1]}]")
    i = bisect_left(axis, x)
    if axis[i] == x:
        return [(i,1.)]
    t = (x-axis[i-1])/(axis[i]-axis[i-1])
    return [(i-1,1-t),(i,t)]


def _pair_array(values, shape):
    import numpy as np
    a = np.asarray(values)
    if a.shape != (*shape,2) or a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError(f"require finite real-imaginary pairs over {shape}")
    return a.astype(float)


def _tables(materials, names):
    import numpy as np
    from . import tetra_wave
    if set(materials) != set(names):
        raise ValueError("supply exactly one material per used region")
    tables = {}
    for name, m in materials.items():
        if (set(m) != {"source","temperature_K","wavelength_nm","epsilon_r","conductivity_W_mK"}
                or not isinstance(m["source"],str) or not m["source"].strip()):
            raise ValueError("require material source, axes, permittivity and thermal conductivity")
        t, w = m["temperature_K"], m["wavelength_nm"]
        _axis(t)
        _axis(w)
        if np.ndim(m["epsilon_r"]) == 5:
            eps = _pair_array(m["epsilon_r"], (len(t),len(w),3,3))
            # Check every knot, including those outside the current scan.
            tetra_wave._material(eps.reshape(-1,3,3,2), len(t)*len(w))
        else:
            eps = _pair_array(m["epsilon_r"], (len(t),len(w)))
            if (eps[:,:,1] < 0).any():
                raise ValueError("passive materials only")
        tables[name] = t,w,eps
    return tables


def _lines(drives, names):
    import numpy as np
    lines = {}
    for drive in drives:
        w = drive["wavelength_nm"]
        if not _positive(w):
            raise ValueError("require positive vacuum wavelength_nm")
        if set(drive) == {"wavelength_nm","regions_A_m2"}:
            currents = drive["regions_A_m2"]
            if not currents or not set(currents) <= set(names):
                raise ValueError("unknown or empty source regions")
            j = [currents.get(name, [[0,0]]*3) for name in names]
        elif set(drive) == {"wavelength_nm","current_A_m2"}:
            j = drive["current_A_m2"]
        else:
            raise ValueError("supply region or cell currents")
        lines.setdefault(w,np.zeros((len(names),3,2)))[:] += _pair_array(j,(len(names),3))
    if not lines:
        raise ValueError("supply optical drives")
    return lines


def solve(*, mesh, materials, drives, optical, thermal, initial_K, tolerance_K,
          max_iterations, relaxation=1., background_W=None):
    """Return a consistent optical iterate, its thermal response and raw mismatch."""
    from . import tetra_mesh, tetra_wave

    def response(w, j, eps):
        wave = tetra_wave.solve(mesh=mesh,wavelength_nm=w,epsilon_r=eps,
                                current_A_m2=j.tolist(),boundaries=optical)
        return dict(wavelength_nm=w,epsilon_r=eps,wave=wave)

    def deposit(responses):
        return [r["wave"]["absorbed_W"] for r in responses], {}

    mesh = tetra_mesh.validate(mesh)
    return _iterate(mesh, materials, _lines(drives, mesh["regions"]), response, deposit,
                    thermal, initial_K, tolerance_K, max_iterations, relaxation, background_W)


def _iterate(mesh, materials, lines, response, deposit, thermal, initial_K, tolerance_K,
             max_iterations, relaxation, background_W, transient=None):
    """Shared local thermo-optic iteration for fixed currents or incoming waves."""
    import numpy as np
    from . import tetra_heat

    names = mesh["regions"]
    tables = _tables(materials,names)
    count = len(names)
    if (type(max_iterations) != int or max_iterations < 1 or not _positive(tolerance_K)
            or not _positive(relaxation) or relaxation > 1):
        raise ValueError("require positive iterations, tolerance and relaxation <= 1")
    temp = np.asarray([initial_K]*count if _positive(initial_K) else initial_K)
    extra = np.zeros(count) if background_W is None else np.asarray(background_W)
    for a in (temp, extra):
        if (a.shape != (count,) or a.dtype.kind not in "fiu"
                or not np.isfinite(a).all() or (a < 0).any()):
            raise ValueError("require finite nonnegative cell data")
    conductivity = [materials[n]["conductivity_W_mK"] for n in names]
    # Reduce the fixed spectral axis once per region and line.
    samples = {w:{n:(t,sum(f*e[:,i,:] for i,f in _weights(axis,w)))
                  for n,(t,axis,e) in tables.items()} for w in lines}
    history = []
    for iteration in range(max_iterations):
        responses = []
        heat = extra.astype(float)
        for w, j in lines.items():
            eps = []
            for n, x in zip(names,temp):
                axis, table = samples[w][n]
                eps.append(sum(f*table[i] for i,f in _weights(axis,x)).tolist())
            responses.append(response(w, j, eps))
        powers, details = deposit(responses)
        for power in powers:
            heat += power
        state = tetra_heat.solve(mesh=mesh,conductivity_W_mK=conductivity,
                                 absorbed_W=heat.tolist(),boundaries=thermal, **(transient or {}))
        delta = np.asarray(state["cell_K"])-temp
        error = float(np.max(np.abs(delta)))
        # Never certify an iterate whose resulting cell means leave the table.
        for n, x in zip(names,state["cell_K"]):
            _weights(tables[n][0],x)
        history.append(dict(iteration=iteration+1, mismatch_K=error,
                            peak_K=max(state["node_K"]),heat_W=float(heat.sum()),
                            optical_residual_W=[r["wave"]["residual_W"] for r in responses],
                            thermal_residual_W=state["residual_W"]))
        if error <= tolerance_K or iteration+1 == max_iterations:
            break
        temp = (1-relaxation)*temp + relaxation*np.asarray(state["cell_K"])
    return dict(status="converged" if error <= tolerance_K else "unresolved",
                optical_temperature_K=temp.tolist(),lines=responses,thermal=state,
                heat_W=heat.tolist(),history=history,
                region_heat_W={n:math.fsum(q for region,q in zip(names,heat) if region==n)
                               for n in tables},
                sources={n:m["source"] for n,m in materials.items()}, **details)


def example():
    """Two synthetic media, two colors, and overlapping coherent current sources."""
    def material(k, e, loss):
        return dict(source="synthetic",temperature_K=[280,420],wavelength_nm=[500,700],
                    conductivity_W_mK=k,
                    epsilon_r=[[[e,loss],[e-.2,loss*.8]],
                               [[e+.15,loss*1.3],[e-.1,loss]]])
    sides = ["xmin","xmax","ymin","ymax","zmin","zmax"]
    grid = dict(axes_nm=[[0,70,155],[0,80,150],[0,50,140]],
                regions=[[["base","film"],["base","film"]]]*2)
    def drive(w,j):
        return dict(wavelength_nm=w,regions_A_m2=dict(film=[[j,0],[0,j/2],[0,0]]))
    args = dict(mesh={"$result":["grid"]},
                materials=dict(base=material(3,2.2,.01),film=material(.8,4,.35)),
                drives=[drive(532,2e10),drive(532,-5e9),drive(640,1e10)],
                thermal={s:dict(temperature_K=300) if s=="zmin" else {} for s in sides},
                optical={s:1. for s in sides},
                initial_K=300,tolerance_K=1e-7,max_iterations=20)
    return dict(steps=[dict(id="grid",call="tetra_mesh.box",arguments=grid),
                       dict(id="device",call="tetra_device.solve",arguments=args)],
                outputs={"$result":["device"]})
