"""Map independent finite-gate rounding radii to outer reading errors."""
from fractions import Fraction
from math import inf, isfinite, nextafter
from .guided_gate_floor import _readings


def expanded(gate, *, center_ns, width_ns, reading_uW):
    """Uniform exposure quantiles move by at most C + W/4 on average."""
    if any(type(x) is not int or x < 0 for x in (center_ns, width_ns, reading_uW)):
        raise ValueError("supply nonnegative integer rounding radii")
    rows = _readings(**gate)
    center, width = Fraction(center_ns, 10**9), Fraction(width_ns, 10**9)
    slope = Fraction(gate["gain"][1])*Fraction(gate["slew_W_s"])
    extra = Fraction(reading_uW, 10**6)+slope*(center+width/4)
    result = []
    for original, (_, w, _, _, e) in zip(gate["readings"], rows):
        if w <= width:
            raise ValueError("rounded widths must stay positive")
        exact = e+extra
        try:
            value = float(exact)
        except OverflowError as exc:
            raise ValueError("rounding exceeds numeric range") from exc
        if value < exact:
            value = nextafter(value, inf)
        if not isfinite(value):
            raise ValueError("nonfinite rounding budget")
        result.append([*original[:4], value])
    return result
