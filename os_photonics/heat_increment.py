"""Power errors in a paired homogeneous and graded field calculation."""
import numpy as np


def split(*, volumes_nm3, wavelength_nm, irradiance_W_m2, continuum_delta_W,
          uniform_index, point_indices, fitted_indices, exact_base, exact_final,
          solved_base, solved_final):
    """Return signed W terms on identical sites, with peak E normalized to incident E.

    The base field substitution holds the complex field increment fixed.
    All fields use one common Cartesian frame and phase reference.
    """
    v = np.asarray(volumes_nm3, float)
    n = np.asarray([point_indices, fitted_indices], complex)
    fields = np.asarray([exact_base, exact_final, solved_base, solved_final], complex)
    if (v.ndim != 1 or not v.size or not np.all(v > 0)
            or n.shape != (2, v.size) or fields.shape != (4, v.size, 3)
            or not 0 < wavelength_nm < np.inf or not 0 < irradiance_W_m2 < np.inf
            or np.ndim(uniform_index) or np.ndim(continuum_delta_W)
            or not np.isrealobj(continuum_delta_W)
            or not all(np.isfinite(a).all() for a in
                       (v, n, fields, uniform_index, continuum_delta_W))):
        raise ValueError("expected finite matched fields, indices, power and positive scales")
    weights = v*(2*np.pi/wavelength_nm*irradiance_W_m2*1e-18)

    def heat(index, field):
        return (weights*np.imag(index**2))@np.sum(abs(field)**2, axis=1)

    a, b, c, d = fields
    original = heat(uniform_index, a)
    actual = heat(uniform_index, c)
    levels = np.array([continuum_delta_W, heat(n[0], b)-original,
                       heat(n[1], b)-original, heat(n[1], c+(b-a))-actual,
                       heat(n[1], d)-actual])
    terms = np.diff(levels)
    if not np.isfinite(terms).all():
        raise ArithmeticError("nonfinite power error")
    return dict(zip(("sampling_W", "weight_W", "base_field_W", "increment_field_W"),
                    terms.tolist()))
