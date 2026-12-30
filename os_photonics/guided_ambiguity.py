"""Frequency-uniform ambiguity test for two full-face heat profiles."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix


def pair_bound(*, thermal, peak_W, edges, first, second, density_cap, error_K):
    """Bound every cell mean difference over all real heating frequencies.

    Use common normalized depth edges from vacuum to support. Supply
    nonnegative densities per unit normalized depth, integrated to one.
    error_K applies independently to each real and imaginary component.
    A successful test refers to data at the midpoint of the two responses.
    """
    import numpy as np

    x, a, b = map(np.asarray, (edges, first, second))
    if (not _finite(peak_W) or peak_W <= 0 or not _finite(error_K) or error_K < 0
            or not _finite(density_cap) or density_cap < 1
            or x.ndim != 1 or x.size < 2 or a.shape != (x.size-1,) or b.shape != a.shape
            or any(v.dtype.kind not in "fiu" or not np.isfinite(v).all() for v in (x, a, b))):
        raise ValueError("need real edges and densities, positive watts, cap and uncertainty")
    x, a, b = (v.astype(float) for v in (x, a, b))
    widths = np.diff(x)
    if (x[0] != 0 or x[-1] != 1 or min(widths) <= 0 or
            any(min(v) < 0 or max(v) > density_cap or abs(v @ widths-1) > 1e-13 for v in (a, b))):
        raise ValueError("need ordered full-depth edges and normalized capped profiles")
    thermal_matrix(**thermal, frequency_Hz=0.)
    cap = thermal["cap"]
    scale = peak_W*cap["thickness_m"]/(thermal["area_m2"]*cap["conductivity_W_mK"])
    delta = a-b
    # Equal total flux gives zero steady difference below the contact.
    # In normalized depth U'' = -scale*delta. Integrate from the rear
    # with zero value and slope. Three-point Gauss integrates U^2 exactly.
    nodes, weights = np.polynomial.legendre.leggauss(3)
    value = slope = square = 0.
    dc = [value]
    for width, source in zip(widths[::-1], delta[::-1]):
        distance = width*(nodes+1)/2
        temp = value+distance*(slope-.5*scale*source*distance)
        square += width/2*(weights @ (temp*temp))
        value += width*(slope-.5*scale*source*width)
        slope -= width*scale*source
        dc.append(value)
    # Capacity-weighted L2 contraction, followed by Cauchy-Schwarz
    # over any one cell of normalized width 1/count.
    limit = np.sqrt(thermal["count"]*square)
    if not np.isfinite(limit):
        raise ValueError("nonfinite heat bound")
    outer = delta @ np.diff(np.minimum(x, .5))
    depth = delta @ np.diff(.5*x*x)
    return dict(status="ambiguous" if limit <= 2*error_K else "unresolved",
                difference_bound_K=float(limit), dc_edges_K=dc[::-1],
                outer_half_gap=float(abs(outer)), depth_gap=float(abs(depth)))
