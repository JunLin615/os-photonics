"""Single coherent receiver with common reference and independent Poisson counting."""
from math import sinh, cosh, isfinite, exp, floor
from .mode_counts import H, C


def _disks(rows):
    disks = [(complex(a), float(r)) for a, r in rows]
    if not disks or not all(isfinite(abs(a)) and isfinite(r) and r >= 0 for a, r in disks):
        raise ValueError("expected nonempty (complex amplitude, nonnegative radius) pairs")
    return disks


def coincidence(first, second):
    """Find an identical incident receiver amplitude under two possible calibrations."""
    left, right = _disks(first), _disks(second)
    for i, (a, r) in enumerate(left):
        for j, (b, s) in enumerate(right):
            if abs(a-b) <= r+s:
                z = a if r == 0 else b if s == 0 else a+(b-a)*(r/(r+s))
                if abs(z-a) <= r and abs(z-b) <= s:
                    return dict(indices=[i, j], amplitude=[z.real, z.imag])
    return None


def _tail(total, mean, threshold):
    # Right tail of N+ - N-. For t >= 0 both coefficients of total
    # and difference are nonnegative. Any fixed t gives a valid bound.
    if threshold <= mean:
        return 1.
    lo, hi = 0., 1.
    for _ in range(36):
        t = (lo+hi)/2
        if total*sinh(t)+mean*cosh(t) > threshold:
            hi = t
        else:
            lo = t
    exponent = 2*total*sinh(lo/2)**2+mean*sinh(lo)-lo*threshold
    return exp(max(-700., min(0., exponent)))


def assess(*, first, second, wavelength_nm, reference_W, reference_error,
           efficiency, seconds, dark_s):
    """Worst-case equal-prior risk bound. Inputs are unions of complex disks in √W."""
    if not (all(map(isfinite, (wavelength_nm, reference_W, reference_error, efficiency, seconds, dark_s)))
            and min(wavelength_nm, seconds) > 0 and min(reference_W, reference_error, dark_s) >= 0
            and 0 < efficiency <= 1):
        raise ValueError("invalid dark rate, efficiency, photon or reference settings")
    factor = efficiency*seconds*wavelength_nm*1e-9/(H*C)
    ref = reference_W**.5
    dr = ref*reference_error

    def envelope(disks):
        rows = []
        for a, r in _disks(disks):
            total = 2*seconds*dark_s+factor*((abs(a)+r)**2+(ref+dr)**2)
            nominal = 2*factor*ref*a.real
            radius = 2*factor*(ref*r+dr*(abs(a)+r))
            rows.append((total, nominal-radius, nominal+radius))
        if not all(isfinite(x) for row in rows for x in row):
            raise ArithmeticError("nonfinite count envelope")
        return rows

    a, b = envelope(first), envelope(second)
    for i, (left, right) in enumerate(((a, b), (b, a))):
        lo, hi = max(v[2] for v in left), min(v[1] for v in right)
        if lo >= hi:
            continue
        k = floor(lo/2+hi/2)
        miss = max(_tail(total, upper, k+1) for total, _, upper in left)
        false = max(_tail(total, -lower, -k) for total, lower, _ in right)
        return dict(status="bounded", low_index=i, max_low_difference=k,
                    tails=[miss, false], upper=min(.5, (miss+false)/2))
    return dict(status="overlap", upper=.5)
