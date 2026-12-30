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
