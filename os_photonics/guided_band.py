"""Closed-form thermoelastic drives for guided mechanical modes."""
from .film_loads import _finite, _vector


def continuous_band(*, size_m, modes, power_W, force_N, readout, frequency_Hz, conductivity_W_mK,
                    capacity_J_m3K, E_Pa, nu, alpha_per_K, density_kg_m3, mass_per_s):
    """Return individual and combined heat and pressure paths of selected modes.

    Each (i,j,k) triple takes raw surface moments for cos(i π x/Lx)
    cos(j π y/Ly) and the axial shape cos((k+1/2) π z/h). The signed
    readout moment excludes the factor two for reflection.
    """
    import numpy as np

    if (not _vector(size_m, 3) or min(size_m) <= 0 or not isinstance(modes, (list, tuple))
            or not modes or any(not _vector(m, 3) or any(type(i) is not int or i < 0 for i in m)
                                for m in modes)
            or len(set(map(tuple, modes))) != len(modes)
            or any(not _vector(v, len(modes)) for v in (power_W, force_N, readout))
            or not all(_finite(x) and x > 0 for x in (conductivity_W_mK, capacity_J_m3K, E_Pa, density_kg_m3))
            or not _finite(nu) or not -1 < nu < .5 or not _finite(alpha_per_K)
            or not all(_finite(x) and x >= 0 for x in (mass_per_s, frequency_Hz))):
        raise ValueError("supply distinct mode triples, real moments and physical homogeneous constants")
    x, y, h = size_m
    i, j, k = np.asarray(modes).T
    beta = (k+.5)*np.pi
    lateral = (np.pi*i/x)**2+(np.pi*j/y)**2
    omega = 2*np.pi*frequency_Hz
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    mass = density_kg_m3*x*y*h/(2*(1.+(i > 0))*(1.+(j > 0)))
    eigenvalue = (mu*lateral+axial*(beta/h)**2)/density_kg_m3
    pole = eigenvalue-omega**2+1j*omega*mass_per_s
    if np.any(abs(pole) < 1e-12*eigenvalue):
        raise ValueError("unresolved mechanical pole")

    # Integral of sinh(a(1-t)) sin(beta t)/(a cosh a), t in [0,1].
    a = h*np.sqrt(lateral+1j*omega*capacity_J_m3K/conductivity_W_mK)
    tanhc = np.divide(np.tanh(a), a, out=np.ones_like(a), where=a != 0)
    sech = 2*np.exp(-a)/(1+np.exp(-2*a))
    overlap = (beta*tanhc-(-1.)**k*sech)/(a*a+beta*beta)
    thermal = -E_Pa*alpha_per_K/(1-2*nu)*h/conductivity_W_mK*np.asarray(power_W)*beta*overlap
    response = 2*np.asarray(readout)/(mass*pole)
    paths = response[:, None]*np.column_stack((thermal, force_N))
    if not np.isfinite(paths).all():
        raise ValueError("nonfinite modal response")
    return dict(mass_kg=mass, natural_Hz=np.sqrt(eigenvalue)/(2*np.pi), denominator_per_s2=pole,
                thermal_load_N=thermal, paths_m=paths, sum_m=paths.sum(axis=0))


def replace_band(*, analytical, fine, coarse_xy, coarse_z, coarse_both, min_cosine):
    """Replace a complete matched band, retaining and extrapolating only its complement.

    Mesh inputs follow guided_subspace.refine_subspace. The caller matches
    physical loads, landmark span and mode selection to continuous_band.
    """
    import numpy as np
    from .guided_subspace import _parts

    if not _finite(min_cosine) or not 0 <= min_cosine <= 1:
        raise ValueError("need a minimum principal cosine between zero and one")
    paths = np.asarray(analytical["paths_m"], complex)
    if paths.ndim != 2 or paths.shape[1] != 2 or not paths.size or not np.isfinite(paths).all():
        raise ValueError("need heat and force paths for a complete matched band")
    complements = []
    for item in (fine, coarse_xy, coarse_z, coarse_both):
        cosines = item[0]["principal_cosines"]
        if (not _vector(cosines, len(paths)) or min(cosines) < min_cosine or max(cosines) > 1+1e-10
                or len(item[0]["readout_per_sqrt_kg"]) != len(paths)):
            raise ValueError("band and landmarks do not match")
        complements.append(_parts(item)[1])
    f, x, z, both = complements
    band = paths.sum(axis=0)
    background = (16*f-4*x-4*z+both)/9
    if not np.isfinite([band+f, band+background]).all():
        raise ValueError("nonfinite band replacement")
    return dict(analytical_m=band, fine_m=band+f, extrapolated_m=band+background,
                complement_m=background)
