"""Sitewise derivatives of a voxeliter spherical receiver. Requires NumPy."""
import numpy as np


def receiver(run, case, *, direction, analyzer):
    """Return S=-ik c†F, its complex derivatives and the two material fields.

    Use a voxeliter sphere request in vacuum and a solver such as solve.
    Both field arrays have shape (sites, 3) in Cartesian lab coordinates.
    The derivative vector includes each site's volume. Keep geometry,
    illumination, receiver and interaction corrections fixed.
    """
    if (case.get("task") != "voxeliter" or not case.get("sphere")
            or case.get("background_n", 1) != 1 or "defect_probe" in case):
        raise ValueError("expected a vacuum voxeliter sphere without a defect probe")
    u = np.asarray(direction)
    c = np.asarray(analyzer, dtype=complex)
    if (u.shape != (3,) or not np.isrealobj(u) or c.shape != (3,)
            or not abs(np.linalg.norm(u)-1) <= 1e-12
            or not abs(np.linalg.norm(c)-1) <= 1e-12 or not abs(c@u) < 1e-12):
        raise ValueError("expected unit observation direction and transverse unit analyzer")
    u = u.astype(float)

    def solve(query):
        result = run(query)["result"]
        if result["status"] != "converged":
            raise ArithmeticError(result["status"])
        return result["moments"]

    forward = solve(case)
    reverse = dict(case, direction=(-u).tolist(),
                   polarization=np.column_stack((c.real, -c.imag)).tolist())
    reverse.pop("counter", None)
    reverse.pop("force_irradiance_W_m2", None)
    backward = solve(reverse)
    sites = [tuple(s["ijk"]) for s in forward]
    if sites != [tuple(s["ijk"]) for s in backward]:
        raise ArithmeticError("mismatched site ordering")

    def unpack(rows, key):
        return np.asarray([s[key] for s in rows])@np.array([1, 1j])

    k = 2*np.pi/case["wavelength_nm"]
    points = np.array([s["center_nm"] for s in forward])
    volumes = np.array([s["material_volume_nm3"] for s in forward])
    p = unpack(forward, "moment_nm3")
    signal = -1j*k**3*(np.exp(-1j*k*(points@u))@(p@c.conj()))
    E = unpack(forward, "material_field")
    A = unpack(backward, "material_field")
    deps = -1j*k**3/(4*np.pi)*volumes*np.sum(E*A, axis=1)
    sphere = case["sphere"]
    if "site_indices" in sphere:
        indices = {tuple(s["ijk"]): s["n"] for s in sphere["site_indices"]}
        n = [indices[site] for site in sites]
    else:
        n = [sphere["n"]]*len(sites)
    index = np.array([complex(*v) if isinstance(v, (list, tuple)) else complex(v) for v in n])
    return dict(ijk=sites, points_nm=points, volumes_nm3=volumes, S=signal,
                dS_deps=deps, dS_dn=2*index*deps, forward=E, reverse=A)


def axial(run, *, sphere, wavelength_nm, irradiance_W_m2, direction, transverse, counter,
          spin, rtol=1e-12, flux_gradients=False):
    """Axial force and site index derivatives for a circular vacuum sphere drive."""
    from .pair_recoil import integrate

    z, x = np.asarray(direction, float), np.asarray(transverse, float)
    if (z.shape != (3,) or x.shape != (3,) or spin not in (-1, 1)
            or not abs(x@z) <= 1e-12 or not abs(x@x-1) <= 1e-12 or not abs(z@z-1) <= 1e-12):
        raise ValueError("expected orthogonal unit vectors and circular spin")
    frame = np.stack([x, np.cross(z, x), z])
    case = dict(task="voxeliter", sphere=sphere, wavelength_nm=wavelength_nm,
                force_irradiance_W_m2=irradiance_W_m2, direction=z.tolist(),
                polarization=(frame[:2].T*[1, spin]/np.sqrt(2)).tolist(),
                counter=dict(amplitude=[counter.real, counter.imag]),
                max_cells=512, pair_cache_bytes=1048576, rtol=rtol)

    def solve(**kw):
        result = run(dict(case, **kw))["result"]
        if result["status"] != "converged":
            raise ArithmeticError(result["status"])
        return result

    sites = solve()["moments"]
    points = np.array([s["center_nm"] for s in sites])
    density = 4*np.pi*((np.array([s["moment_nm3"] for s in sites])@np.array([1, 1j]))@frame.T)
    force = integrate(points_nm=points@frame.T, polarization_nm3=density, wavelength_nm=wavelength_nm,
                      irradiance_W_m2=irradiance_W_m2, counter=counter, spin=spin,
                      axial_gradient=True, flux_gradients=flux_gradients)
    ids = [s["ijk"] for s in sites]
    result = dict(ijk=ids, points_nm=points, axial_N=force["force_N"][2])
    if flux_gradients:
        result.update(net_W=force["net_W"], torque_Nm=force["torque_vector_Nm"][2])
    for unit in (("N", "W", "Nm") if flux_gradients else ("N",)):
        key = "gradient_"+unit+"_nm3"
        gradient = force[key]@frame
        rows = [dict(ijk=s["ijk"], gradient=np.column_stack([v.real, v.imag]).tolist())
                for s, v in zip(sites, gradient)]
        out = solve(index_gradient=rows)["index_gradient"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        if ids != [s["ijk"] for s in out["sites"]]:
            raise ArithmeticError("mismatched site ordering")
        result[key] = gradient
        for component in ("real", "imag"):
            result[component+"_"+unit] = np.array([s["d_"+component] for s in out["sites"]])
    return result
