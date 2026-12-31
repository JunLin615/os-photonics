"""Real distributed current ports on a frozen optical state."""
import math

from . import tetra_mesh, tetra_wave


def _pairs(a):
    import numpy as np
    return np.stack((a.real,a.imag),axis=-1).tolist()


def solve(*, mesh, wavelength_nm, epsilon_r, boundaries, profiles_m2_inv,
          reference_ohm, incident_sqrt_W, reflection=None, mu_r=None,
          external_loads=None):
    """Compute Z and S, then verify coherent port work by a combined field solve."""
    import numpy as np
    mesh = tetra_mesh.validate(mesh)
    names = list(profiles_m2_inv)
    if (not names or any(not isinstance(n,str) or not n.strip() for n in names)
            or set(incident_sqrt_W) != set(names)
            or type(reference_ohm) not in (float,int)
            or not math.isfinite(reference_ohm) or reference_ohm <= 0):
        raise ValueError("supply named profiles, matched incident keys and positive reference resistance")
    cells = mesh["tetrahedra"]
    profiles = np.asarray([profiles_m2_inv[n] for n in names])
    incident = np.asarray([incident_sqrt_W[n] for n in names])
    if (profiles.shape != (len(names),len(cells),3) or incident.shape != (len(names),2)
            or any(a.dtype.kind not in "fiu" or not np.isfinite(a).all() for a in (profiles,incident))
            or not profiles.any(axis=(1,2)).all()):
        raise ValueError("require nonzero real cell profiles and incident complex pairs")
    xyz = np.asarray(mesh["vertices_nm"])[cells]*1e-9
    volumes = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6
    fixed = incident @ [1,1j]
    gamma = np.zeros((len(names),len(names)), complex)
    if reflection is not None:
        if (not isinstance(reflection, dict) or set(reflection) != set(names)
                or any(not isinstance(row, dict) or set(row) != set(names)
                       for row in reflection.values())):
            raise ValueError("supply a complete named reflection matrix")
        values = np.asarray([[reflection[i][j] for j in names] for i in names])
        if (values.shape != (*gamma.shape,2) or values.dtype.kind not in "fiu"
                or not np.isfinite(values).all()):
            raise ValueError("require complex reflection pairs")
        gamma = values @ [1,1j]
    # Explicit matched loss channels tap the outgoing field coherently.
    loads = [] if external_loads is None else external_loads
    if not isinstance(loads, list):
        raise ValueError("require a list of external load channels")
    taps = np.empty((len(loads),len(names)), complex)
    for i, load in enumerate(loads):
        if (set(load) != {"cell","coupling"} or type(load["cell"]) is not int
                or not 0 <= load["cell"] < len(cells)
                or not isinstance(load["coupling"],dict) or set(load["coupling"]) != set(names)):
            raise ValueError("require a mesh cell and complete named load coupling")
        row = np.asarray([load["coupling"][n] for n in names])
        if row.shape != (len(names),2) or row.dtype.kind not in "fiu" or not np.isfinite(row).all():
            raise ValueError("require complex load coupling pairs")
        taps[i] = row @ [1,1j]
    if np.linalg.svd(np.vstack((gamma,taps)),compute_uv=False)[0] > 1+1e-13:
        raise ValueError("external reflection and load channels must be jointly passive")

    prepared = tetra_wave.prepare(mesh=mesh,wavelength_nm=wavelength_nm,epsilon_r=epsilon_r,
                                  boundaries=boundaries,mu_r=mu_r)

    def run(j):
        return prepared(current_A_m2=_pairs(j))

    columns = []
    for profile in profiles:
        field = np.asarray(run(profile)["field_V_m"]) @ [1,1j]
        columns.append(-np.einsum("pci,ci,c->p", profiles, field, volumes))
    z = np.column_stack(columns)
    ident = np.eye(len(names))
    s = np.linalg.solve(z+reference_ohm*ident,z-reference_ohm*ident)
    loop = ident-gamma@s
    singular = np.linalg.svd(loop,compute_uv=False)
    if singular[-1] <= np.finfo(float).eps * len(names) * max(1.,singular[0]):
        raise ValueError("unresolved external reflection resonance")
    a = np.linalg.solve(loop, fixed)
    b = s@a
    returned = gamma@b
    source = abs(a)**2-abs(returned)**2
    load = abs(b)**2-abs(returned)**2
    tap_waves = taps@b
    tap_power = abs(tap_waves)**2
    current = math.sqrt(2/reference_ohm)*(a-b)
    j = np.einsum("p,pci->ci",current,profiles)
    wave = run(j)
    net = abs(a)**2-abs(b)**2
    return dict(channels=names,reference_ohm=reference_ohm,wavelength_nm=wavelength_nm,
                impedance_ohm=_pairs(z),S=_pairs(s),outgoing_sqrt_W=_pairs(b),
                incident_sqrt_W=_pairs(a),returned_sqrt_W=_pairs(returned),
                fixed_sqrt_W=_pairs(fixed),loop_min_singular=float(singular[-1]),
                loop_error_sqrt_W=float(np.max(abs(a-returned-fixed))),
                source_net_W=source.tolist(),external_net_W=load.tolist(),
                external_loss_W=float(load.sum()),
                load_cells=[item["cell"] for item in loads],
                load_sqrt_W=_pairs(tap_waves),load_W=tap_power.tolist(),
                untapped_W=float(load.sum()-tap_power.sum()),
                current_A=_pairs(current),net_W=net.tolist(),wave=wave,
                drive=dict(wavelength_nm=wavelength_nm,current_A_m2=_pairs(j)),
                reciprocity_error=float(abs(s-s.T).max()),
                largest_singular_value=float(np.linalg.svd(s,compute_uv=False)[0]),
                residual_W=float(net.sum()-wave["input_W"]))
