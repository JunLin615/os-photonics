"""Independent rectangular receiver integrals for point heat in a mixed cube."""
import numpy as np
from scipy.special import ndtr


def probabilities(*, point_m, receiver_m, length_m, diffusivity_m2_s, ages_s, periods):
    """Fraction of an impulse in the box, before dividing by its volume.

    Insulated faces except for the zero-temperature face at z=0.
    Finite image approximation without clipping or a truncation certificate.
    """
    point, box, age = (np.asarray(x, float) for x in (point_m, receiver_m, ages_s))
    if (not 0 < length_m < np.inf or not 0 < diffusivity_m2_s < np.inf
            or type(periods) is not int or periods < 0 or point.shape != (3,)
            or box.shape != (3, 2) or np.any(box[:, 0] >= box[:, 1])
            or not np.all((age > 0) & (age < np.inf))
            or not all(np.all((v >= 0) & (v <= length_m)) for v in (point, box))):
        raise ValueError("expected a covered point, receiver and positive diffusion times")
    sigma = np.sqrt(2*diffusivity_m2_s*age)
    if not np.all((sigma > 0) & (sigma < np.inf)):
        raise ArithmeticError("unresolved diffusion distance")
    result = np.ones_like(age)
    for axis, (x, (lo, hi)) in enumerate(zip(point, box)):
        mass = np.zeros_like(age)
        for j in range(-periods, periods+1):
            # Odd reflection at the bath, even reflection at the far face.
            phase = -1 if axis == 2 and j % 2 else 1
            for sign in (1, -1):
                source = 2*j*length_m+sign*x
                a, b = lo-source, hi-source
                if a > 0:
                    a, b = -b, -a
                mass += phase*(sign if axis == 2 else 1)*(ndtr(b/sigma)-ndtr(a/sigma))
        result *= mass
    if not np.isfinite(result).all():
        raise ArithmeticError("unresolved image sum")
    return result
