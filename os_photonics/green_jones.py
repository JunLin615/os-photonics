"""Counterpropagating Jones pairs for weak angular shells (NumPy, SciPy)."""
import numpy as np
from .green_stress import series, radiation


def basis(**settings):
    """Four standing-wave Green series at unit field, same origin and lab axes."""
    return {(s, t): dict(series(spin=s, counter=t, **settings),
                         windings=tuple(settings["harmonics"]))
            for s in (-1, 1) for t in (-1, 1)}


def illuminate(*, channels, forward, reverse, degree):
    """Superpose complex Cartesian xy fields before computing outgoing power.

    Supply the unmodified result of basis(). Irradiance scales a unit vector.
    """
    fields = np.asarray([forward, reverse], complex)
    if fields.shape != (2, 2) or not np.isfinite(fields).all():
        raise ValueError("expected two finite xy field pairs")
    if set(channels) != {(-1, -1), (-1, 1), (1, -1), (1, 1)}:
        raise ValueError("need four standing waves")
    terms = 0
    for (s, t), channel in channels.items():
        if channel["counter"] != t or channel["spin"] != s:
            raise ValueError("channel basis mismatch")
        # Invert the sum and difference standing waves for each lab spin.
        x, y = fields[0]+t*fields[1]
        terms = terms + (x-1j*s*y)/(2*np.sqrt(2))*channel["terms_nm"]
    result = radiation(expansion=dict(channels[1, 1], terms_nm=terms), degree=degree)
    # surface_stress uses the explicit waves instead of the circular defaults.
    result["radiation"].update(counter=0j, spin=1,
                               waves=(np.array([[0, 0, 1], [0, 0, -1]]),
                                      np.pad(fields, ((0, 0), (0, 1)))))
    if not np.isfinite(result["power_W"]).all():
        raise ArithmeticError("nonfinite scattered power")
    return result


def phase_bounds(samples, center_rad, half_width_rad):
    """Component extrema for quadratic observables of E0 + exp(i phi) E1.

    First axis samples phases 0, pi/2, pi, 3pi/2. Returns low and high.
    """
    values = np.asarray(samples, float)
    if (not values.ndim or len(values) != 4 or not np.isfinite(values).all()
            or not np.isfinite(center_rad) or not 0 <= half_width_rad < np.inf):
        raise ValueError("expected finite quadratures, center and nonnegative width")
    offset = values.mean(axis=0)
    a, b = (values[:2]-values[2:])/2
    amplitude = np.hypot(a, b)
    delta = center_rad-np.arctan2(b, a)
    d = np.abs(np.arctan2(np.sin(delta), np.cos(delta)))
    lo = offset+amplitude*np.cos(np.minimum(np.pi, d+half_width_rad))
    hi = offset+amplitude*np.cos(np.maximum(0, d-half_width_rad))
    if not np.isfinite([lo, hi]).all():
        raise ArithmeticError("nonfinite phase bounds")
    return np.stack([lo, hi])


def mirror_quadratures(samples, parity):
    """Project samples at phases 0, pi/2, pi, 3pi/2 onto f(pi-phi)=parity*f(phi).

    For opposed equal x,y inputs, a z-reflection symmetric target and
    rotation order >=3. Supply -1 for axial force and +1 for axial torque,
    net power and total power outside m=±1. No symmetry detection.
    """
    a = np.asarray(samples, float)
    signs = np.asarray(parity, float)
    if (not a.ndim or len(a) != 4 or not np.isfinite(a).all()
            or signs.shape != a.shape[1:] or not np.isin(signs, [-1, 1]).all()):
        raise ValueError("expected four phase rows and one parity sign per observable")
    return .5*a+.5*signs*a[[2, 1, 0, 3]]


def reweight(*, channels, weights):
    """Scale two independent signed index profiles before Jones illumination.

    Supply weights keyed by the two integer windings passed to basis().
    Values multiply the original harmonics. Verify passivity and series
    convergence at the requested weights separately.
    """
    if (not isinstance(weights, dict) or len(weights) != 2
            or any(type(k) is not int or not np.isfinite(complex(v)) for k, v in weights.items())
            or set(channels) != {(-1, -1), (-1, 1), (1, -1), (1, 1)}):
        raise ValueError("expected four standing waves and two finite winding weights")
    a, b = weights
    x, y = complex(weights[a]), complex(weights[b])
    result = {}
    for key, data in channels.items():
        if set(data["windings"]) != {a, b} or (data["spin"], data["counter"]) != key:
            raise ValueError("incompatible Green expansion")
        modes = np.concatenate([np.arange(-l, l+1) for l in range(1, data["order"]+1)])
        terms = np.zeros_like(data["terms_nm"])
        for k, row in enumerate(data["terms_nm"]):
            # Distinct winding numbers identify the multiplicities uniquely.
            for i in range(k+1):
                pick = modes == key[0]+i*a+(k-i)*b
                terms[k][:, pick] = row[:, pick]*(x**i*y**(k-i))
        if not np.isfinite(terms).all():
            raise ArithmeticError("nonfinite scaled series")
        result[key] = dict(data, terms_nm=terms)
    return result


def radial_pair_basis(*, harmonics, **settings):
    """Precompute through degree two for windings 0, ±j, including collisions."""
    if (not isinstance(harmonics, dict) or len(harmonics) != 3
            or any(type(k) is not int for k in harmonics)
            or 0 not in harmonics or sum(harmonics) != 0):
        raise ValueError("expected index harmonics 0, +j and -j")
    return (basis(**settings, harmonics=harmonics, degrees=2),
            basis(**settings, harmonics={0: harmonics[0]}, degrees=2))


def radial_pair_weights(*, expansion, weights):
    """Scale three profiles in the output of radial_pair_basis.

    Check passivity and perturbation error separately at the new weights.
    """
    complete, radial = expansion
    if (not isinstance(weights, dict) or set(weights) != set(complete[1, 1]["windings"])
            or any(type(k) is not int or not np.isfinite(complex(v)) for k, v in weights.items())):
        raise ValueError("expected all three finite weights")
    j = max(weights)
    a, b, c = (complex(weights[k]) for k in (j, -j, 0))
    result = {}
    for key, channel in complete.items():
        order = channel["order"]
        m = np.concatenate([np.arange(-l, l+1) for l in range(1, order+1)])-key[0]
        terms = channel["terms_nm"].copy()
        terms[1] *= np.where(m == 0, c, np.where(m > 0, a, b))
        # m=0 relative to the incident spin admits two paths of opposite
        # winding and the purely radial path. Split before applying weights.
        for mode, gain in ((j, a*c), (-j, b*c), (2*j, a*a), (-2*j, b*b)):
            terms[2, :, m == mode] *= gain
        radial_term = radial[key]["terms_nm"][2, :, m == 0]
        terms[2, :, m == 0] = (a*b*(terms[2, :, m == 0]-radial_term)
                                + c*c*radial_term)
        if not np.isfinite(terms).all():
            raise ArithmeticError("nonfinite scaled series")
        result[key] = dict(channel, terms_nm=terms)
    return result


def nested_basis(*, harmonics, **settings):
    """Second-degree bases for successive nested sets of signed windings."""
    if (not isinstance(harmonics, dict) or not harmonics
            or any(type(j) is not int for j in harmonics)):
        raise ValueError("expected integer windings")
    active = sorted(harmonics)
    layers = []
    while active:
        subset = {j: harmonics[j] for j in active}
        layers.append(basis(harmonics=subset, degrees=2, **settings))
        active = active[1:-1]
    return layers


def _outer_pairs(active):
    # At fixed sum, the smallest and largest can both occur only
    # as partners. Every pair removed at this step has a distinct sum.
    return [(active[0], j) for j in active]+[(j, active[-1]) for j in active[1:]]


def nested_weights(*, expansion, weights):
    """Combine an unmodified nested_basis output with finite signed weights.

    Check passivity of the new profile and series truncation separately.
    """
    if (not isinstance(weights, dict) or not weights
            or any(type(k) is not int or not np.isfinite(complex(v)) for k, v in weights.items())):
        raise ValueError("expected finite weights for integer windings")
    active = tuple(sorted(weights))
    if len(expansion) != (len(active)+1)//2:
        raise ValueError("incomplete nested expansion")
    gain = {k: complex(v) for k, v in weights.items()}
    result = {}
    for key, channel in expansion[0].items():
        order = channel["order"]
        m = np.concatenate([np.arange(-l, l+1) for l in range(1, order+1)])-key[0]
        terms = np.zeros_like(channel["terms_nm"])
        terms[0] = channel["terms_nm"][0]
        for j in active:
            terms[1, :, m == j] = gain[j]*channel["terms_nm"][1, :, m == j]
        for i, layer in enumerate(expansion):
            subset = active[i:len(active)-i]
            if layer[key]["windings"] != subset:
                raise ValueError("mismatched nested windings")
            delta = layer[key]["terms_nm"][2]
            if i+1 < len(expansion):
                delta = delta-expansion[i+1][key]["terms_nm"][2]
            for j, k in _outer_pairs(subset):
                pick = m == j+k
                terms[2][:, pick] += gain[j]*gain[k]*delta[:, pick]
        if not np.isfinite(terms).all():
            raise ArithmeticError("nonfinite scaled series")
        result[key] = dict(channel, terms_nm=terms)
    return result


def axial_flux(*, radiation):
    """Flux from illuminate() outgoing modes and its axial Jones pair.

    Analytic pole extinction and adjacent-order recoil in vacuum. Pass
    the unchanged radiation object, including both xy incident fields.
    """
    n = radiation["order"]
    direction, fields = radiation["waves"]
    a, b = (np.asarray(radiation[key], complex) for key in ("U_nm", "V_nm"))
    irradiance = radiation["irradiance_W_m2"]
    wave = radiation["wavelength_nm"]
    if (type(n) is not int or n < 1 or a.shape != (n*(n+2),) or b.shape != a.shape
            or not np.array_equal(direction, [[0, 0, 1], [0, 0, -1]])
            or np.shape(fields) != (2, 3) or np.any(np.asarray(fields)[:, 2] != 0)
            or not 0 < irradiance < np.inf or not 0 < wave < np.inf):
        raise ValueError("expected an axial Jones radiation record")
    k = 2*np.pi/wave
    scale = irradiance*1e-18
    c = 299792458
    l, m = np.array([(i, j) for i in range(1, n+1) for j in range(-i, i+1)]).T
    power = scale*(abs(a)**2+abs(b)**2)
    pole = abs(m) == 1
    order, spin = l[pole], m[pole]
    ext, angular = [], []
    for sign, (x, y, _) in zip((1, -1), fields):
        # U at the poles is proportional to (1, i*m), V = r cross U.
        u = -spin*np.sqrt((2*order+1)/(16*np.pi))*sign**(order+1)
        scattered = u*(a[pole]-1j*spin*sign*b[pole])
        removed = 4*np.pi*scale/k*((np.conj(x)+1j*spin*np.conj(y))*scattered).imag
        ext.append(removed.sum())
        angular.append(spin@removed)

    # cos(theta) connects neighboring l at fixed m for equal families
    # and the same l for U,V interference.
    j = np.flatnonzero(l < n)
    h = l[j]+1
    upper = j+2*h
    link = np.sqrt((h*h-1)*(h*h-m[j]**2)/(h*h*(4*h*h-1)))
    same = link@(a[j].conj()*a[upper]+b[j].conj()*b[upper]).real
    mixed = (m/(l*(l+1)))@(a.conj()*b).imag
    recoil = 2*scale*(same+mixed)
    values = [(ext[0]-ext[1]-recoil)/c, (sum(angular)-m@power)/(c*k*1e9),
              sum(ext)-power.sum(), power[~pole].sum()]
    if not np.isfinite(values).all():
        raise ArithmeticError("nonfinite multipole flux")
    return dict(zip(("axial_N", "torque_Nm", "net_W", "other_W"), map(float, values)),
                extinction_W=list(map(float, ext)), recoil_W=float(recoil))


def axial_forms(*, channels, degree):
    """Hermitian forms on [forward x,y, reverse x,y] using 16 incident states."""
    def sample(vec):
        out = illuminate(channels=channels, degree=degree, forward=vec[:2], reverse=vec[2:])
        flux = axial_flux(radiation=out["radiation"])
        return np.array([flux[k] for k in names])

    names = ("axial_N", "torque_Nm", "net_W", "other_W")
    eye = np.eye(4)
    diagonal = np.array([sample(row) for row in eye])
    forms = np.array([np.diag(row) for row in diagonal.T], complex)
    for i in range(4):
        for j in range(i+1, 4):
            zero = diagonal[i]+diagonal[j]
            real = (sample(eye[i]+eye[j])-zero)/2
            imag = (zero-sample(eye[i]+1j*eye[j]))/2
            forms[:, i, j] = real+1j*imag
            forms[:, j, i] = real-1j*imag
    if not np.isfinite(forms).all():
        raise ArithmeticError("nonfinite Jones form")
    return dict(zip(names, forms))


def axial_extrema(*, forms, squared_norm):
    """Individual min and max for unconstrained split at fixed total squared norm."""
    if (not np.isfinite(squared_norm) or squared_norm <= 0 or
            set(forms) != {"axial_N", "torque_Nm", "net_W", "other_W"}):
        raise ValueError("expected positive total squared norm and four axial forms")
    result = {}
    for name, matrix in forms.items():
        a = np.asarray(matrix, complex)
        if a.shape != (4, 4) or not np.isfinite(a).all() or not np.array_equal(a, a.conj().T):
            raise ValueError("expected finite Hermitian forms")
        values, vectors = np.linalg.eigh(a)
        bounds = squared_norm*values[[0, -1]]
        if not np.isfinite(bounds).all():
            raise ArithmeticError("nonfinite extrema")
        result[name] = dict(bounds=bounds, inputs=np.sqrt(squared_norm)*vectors[:, [0, -1]].T)
    return result


def spin_budget(*, spin, wavelength_nm, order, symmetry, torque_Nm, net_W, other_W,
                errors=(0, 0, 0)):
    """Necessary passive axial balance for common lab spin and rotational symmetry.

    Both incident arms must have the same lab spin. Outgoing orders
    satisfy |m| <= order and m = spin modulo symmetry. Errors are
    absolute radii for torque, net power and noncentral power in SI.
    """
    et, en, eo = errors
    if (type(spin) is not int or spin not in (-1, 1) or type(order) is not int or order < 1
            or type(symmetry) is not int or symmetry < 3 or wavelength_nm <= 0
            or not np.isfinite([wavelength_nm, torque_Nm, net_W, other_W, et, en, eo]).all()
            or min(et, en, eo) < 0):
        raise ValueError("expected lab spin ±1, finite SI readings and resolved angular orders")
    omega = 2*np.pi*299792458e9/wavelength_nm
    span = symmetry*((order+1)//symmetry)
    residual = omega*torque_Nm-spin*net_W
    excess = abs(residual)-span*other_W
    error = omega*et+en+span*eo
    if not np.isfinite([residual, excess, error, net_W+en, other_W+eo]).all():
        raise ArithmeticError("nonfinite axial budget")
    excluded = excess > error or net_W+en < 0 or other_W+eo < 0
    return dict(status="incompatible" if excluded else "unresolved", span=span,
                residual_W=float(residual), excess_W=float(excess), error_W=float(error))
