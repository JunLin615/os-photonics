"""First complex Green correction to the continuous synthetic film intensity."""
from dataclasses import dataclass
from fractions import Fraction


def intensity(b, index, wave, rear, det, slope, rise, local, lower, upper, second, offset=None, *, error=None):
    """Bound |E det/(2ib)|² below, or above given total field error bounds."""
    from flint import acb, arb
    n = len(local)
    coef = -b*b/(det*n)
    left, right, change = [], [], []
    for j, t in enumerate(local):
        z = arb(2*j+1, 1)/(2*n)
        def value(d, p):
            return (wave*d).cos()-acb(0, 1)*p/index*(wave*d).sin()
        left.append(value(1-z, 1))
        right.append(value(z, rear))
        # n(T)^2-index^2, with a single real temperature interval.
        shift = ((t-rise)+(20-t)*arb(0, 1))/2
        term = coef*(2*index+slope*shift)*slope*shift
        if offset is not None:
            # Preserve the shared real temperature in the nominal term.
            term += coef*(2*index+2*slope*shift+offset)*offset
        change.append(term)
    prefix = acb(0)
    earlier = []
    for v, d in zip(right, change):
        earlier.append(prefix)
        prefix += v*v*d
    suffix = arb(0)
    result = [None]*n
    for j in reversed(range(n)):
        l, v, d = left[j], right[j], change[j]
        # Earlier source cells contribute L_i R_j^2. Later ones
        # contribute R_i L_j R_j. Both orderings on the diagonal
        # are enclosed by L_cell R_cell^2 with interval arguments.
        prior = (v.conjugate()*l*(earlier[j]+v*(v*d))).real
        scale = 1+2*suffix
        if error is None:
            base = lower[j]**2 if scale >= 0 else arb(lower[j]).union(upper[j])**2
            result[j] = (base*scale+2*prior-2*upper[j]*second[j]).max(0).lower()
        else:
            base = upper[j]**2 if scale >= 0 else arb(lower[j]).union(upper[j])**2
            bound = base*scale+2*prior+2*upper[j]*second[j]+error[j]**2
            result[j] = bound.min((upper[j]+error[j])**2).upper()
        suffix += (l*v*d).real
    return result

def index_box(index_micro):
    """Exact requested radii and an enclosing complex rectangle."""
    from flint import arb, acb
    if (not isinstance(index_micro, (list, tuple)) or len(index_micro) != 2
            or any(type(n) is not int or n < 0 for n in index_micro)):
        raise ValueError("use two nonnegative integer index radii in millionths")
    real, loss = [arb(n)/10**6 for n in index_micro]
    if not (real < arb("2.04") and loss < arb(".08")):
        raise ValueError("index and extinction must stay positive")
    return real, loss, acb(arb(0, real), arb(0, loss)) if any(index_micro) else None


@dataclass(frozen=True)
class _Slab:
    low: Fraction
    high: Fraction


def thickness_factor(thickness_ppm):
    """Physical 101 nm film thickness relative to nominal, constant across the device."""
    from flint import arb
    if isinstance(thickness_ppm, _Slab):
        # Signed endpoints in ppm, possibly rational. Construct both
        # independently to avoid rounding gaps between adjacent slabs.
        a, b = thickness_ppm.low, thickness_ppm.high
        if not -10**6 < a <= b < 10**6:
            raise ValueError("invalid signed thickness endpoints")
        def edge(x):
            return 1+arb(x.numerator)/(10**6*x.denominator)
        factor = edge(a).union(edge(b))
        if not factor > 0:
            raise ArithmeticError("positive thickness unresolved")
        return factor
    if type(thickness_ppm) is not int or not 0 <= thickness_ppm < 10**6:
        raise ValueError("physical thickness radius must be integer ppm below one million")
    factor = arb(1, arb(thickness_ppm)/10**6)
    if not factor > 0:
        raise ArithmeticError("positive thickness unresolved")
    return factor
