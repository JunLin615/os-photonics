"""Real distributed current ports on a frozen optical state."""
import math

from . import tetra_mesh, tetra_wave


def _pairs(a):
    import numpy as np
    return np.stack((a.real,a.imag),axis=-1).tolist()


def solve(*, mesh, wavelength_nm, epsilon_r, boundaries, profiles_m2_inv,
          reference_ohm, incident_sqrt_W):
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
    a = incident @ [1,1j]

    def run(j):
        return tetra_wave.solve(mesh=mesh,wavelength_nm=wavelength_nm,epsilon_r=epsilon_r,
                                boundaries=boundaries,current_A_m2=_pairs(j))

    columns = []
    for profile in profiles:
        field = np.asarray(run(profile)["field_V_m"]) @ [1,1j]
        columns.append(-np.einsum("pci,ci,c->p", profiles, field, volumes))
    z = np.column_stack(columns)
    ident = np.eye(len(names))
    s = np.linalg.solve(z+reference_ohm*ident,z-reference_ohm*ident)
    b = s@a
    current = math.sqrt(2/reference_ohm)*(a-b)
    j = np.einsum("p,pci->ci",current,profiles)
    wave = run(j)
    net = abs(a)**2-abs(b)**2
    return dict(channels=names,reference_ohm=reference_ohm,wavelength_nm=wavelength_nm,
                impedance_ohm=_pairs(z),S=_pairs(s),outgoing_sqrt_W=_pairs(b),
                current_A=_pairs(current),net_W=net.tolist(),wave=wave,
                drive=dict(wavelength_nm=wavelength_nm,current_A_m2=_pairs(j)),
                reciprocity_error=float(abs(s-s.T).max()),
                largest_singular_value=float(np.linalg.svd(s,compute_uv=False)[0]),
                residual_W=float(net.sum()-wave["input_W"]))
