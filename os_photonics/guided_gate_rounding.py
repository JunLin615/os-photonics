"""Map independent finite-gate rounding radii to outer reading errors."""
from fractions import Fraction
from math import inf, isfinite, nextafter
from .guided_gate_floor import _readings


def _upper(exact):
    try:
        value = float(exact)
    except OverflowError as exc:
        raise ValueError("rounding exceeds numeric range") from exc
    if value < exact:
        value = nextafter(value, inf)
    if not isfinite(value):
        raise ValueError("nonfinite rounding budget")
    return value


def expanded(gate, *, center_ns, width_ns, reading_uW, shift=False):
    """Use additive errors, or narrower surrogate gates with explicit center shifts."""
    if any(type(x) is not int or x < 0 for x in (center_ns, width_ns, reading_uW)):
        raise ValueError("supply nonnegative integer rounding radii")
    if type(shift) is not bool and shift != "center":
        raise ValueError("choose boolean shift or center")
    rows = _readings(**gate)
    center, width = Fraction(center_ns, 10**9), Fraction(width_ns, 10**9)
    slope = Fraction(gate["gain"][1])*Fraction(gate["slew_W_s"])
    result = []
    for original, (_, w, j, _, e) in zip(gate["readings"], rows):
        if w <= width:
            raise ValueError("rounded widths must stay positive")
        row = list(original)
        distance = center+width/4
        if shift == "center":
            row[2] = _upper(j+center)
            distance = width/4
        elif shift:
            if w <= 2*center:
                raise ValueError("not enough width for the narrower proxy")
            row[1] = _upper(w-2*center)
            row[2] = _upper(j+center)
            distance = (abs(w-Fraction(row[1]))+width)/4
        row[4] = _upper(e+Fraction(reading_uW, 10**6)+slope*distance)
        result.append(row)
    return result
