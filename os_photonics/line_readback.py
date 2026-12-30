"""Keep reported signs conservative after Arb text formatting."""
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction
from flint import arb, ctx


def _fine(value):
    # The usual Arb format prints few significant digits in the radius.
    # Pay for directed decimal conversion only when that affects a decision.
    midpoint = Fraction(str(value.mid().fmpq()))
    radius = Fraction(str(value.rad().fmpq()))
    with localcontext() as context:
        context.prec = ctx.dps+8
        center = Decimal(midpoint.numerator)/Decimal(midpoint.denominator)
        radius += abs(Fraction(center)-midpoint)
        context.rounding = ROUND_CEILING
        error = Decimal(radius.numerator)/Decimal(radius.denominator)
    return f"[{center} +/- {error}]"


def render_force(values, floor, more=True):
    """Return text enclosures and signs confirmed at the working precision."""
    def classify(v):
        return 1 if v > floor else -1 if v < -floor else 0

    text, signs = [], []
    for v in values:
        raw = v.str(more=True) if more else str(v)
        parsed = arb(raw)
        original = classify(v)
        if not parsed.contains(v) or classify(parsed) != original:
            raw = _fine(v)
            parsed = arb(raw)
        if not parsed.contains(v):
            raise ArithmeticError("force text failed enclosure check")
        signs.append(original if classify(parsed) == original else 0)
        text.append(raw)
    return text, signs
