"""Sample characteristic determinant windings over rectangular contours."""
from .film_loads import _finite


def count_modes(matrix, *, real_range, imaginary_range, segments, phase_limit):
    """Compare two nested contour meshes, reporting unresolved phase steps.

    Ranges are in inverse seconds, phase_limit is in radians. Assumes an
    analytic characteristic matrix without poles on or inside the box.
    """
    import numpy as np
    left, right = real_range
    bottom, top = imaginary_range
    if (not all(_finite(x) for x in (left, right, bottom, top, phase_limit))
            or left >= right or bottom >= top or not 0 < phase_limit < np.pi
            or type(segments) is not int or segments < 1):
        raise ValueError("check contour, phase limit and edge divisions")
    corners = [complex(x, y) for x, y in ((left, bottom), (right, bottom),
                                         (right, top), (left, top), (left, bottom))]
    phases = []
    for a, b in zip(corners, corners[1:]):
        for point in np.linspace(a, b, 2*segments, endpoint=False):
            sign = np.linalg.slogdet(matrix(point))[0]
            if not np.isfinite(sign) or sign == 0:
                return dict(status="unresolved_boundary", location_per_s=point)
            phases.append(sign)

    def observe(z):
        increments = np.angle(np.roll(z, -1)*np.conj(z))
        return dict(winding=round(float(increments.sum()/(2*np.pi))),
                    largest_rad=float(max(abs(increments))))

    coarse, fine = (observe(np.array(phases[::step])) for step in (2, 1))
    valid = (coarse["winding"] == fine["winding"] >= 0
             and max(coarse["largest_rad"], fine["largest_rad"]) <= phase_limit)
    return dict(status="sampled" if valid else "unresolved_sampling", coarse=coarse, fine=fine)
