"""Transmit every constant-delay alias to a passive coherent port exclusion."""
from fractions import Fraction as F
from math import inf, isfinite, nextafter


def disk(*, delay_s, separation_Hz, cap, extra_turns=0):
    """Complex unit transfer and absolute hidden-vector error for a bounded delay."""
    from flint import arb
    lo, hi = map(lambda x: F(str(x)), delay_s)
    delta, extra = F(str(separation_Hz)), F(str(extra_turns))
    if lo > hi or not 0 <= cap < inf or extra < 0:
        raise ValueError("need ordered delays and nonnegative cap and phase allowance")

    def ball(x):
        return arb(x.numerator)/x.denominator

    middle = ((lo+hi)*delta/2) % 1
    width = abs(delta)*(hi-lo)/2+extra
    angle = 2*arb.pi()*ball(middle)
    a, b = angle.cos(), angle.sin()
    transfer = complex(float(a), float(b))
    # The analyzer works with binary64. Pay for rounding the disk center.
    error = abs(a-ball(F(transfer.real)))+abs(b-ball(F(transfer.imag)))
    amplitude = max(F(str(cap)), F(float(cap)))
    radius = ball(amplitude)*(2*arb.pi()*ball(width)+error)
    upper = nextafter(float(radius.upper()), inf)
    if not isfinite(upper) or not radius < upper:
        raise ArithmeticError("unresolved disk radius")
    return transfer, upper


def exclude(*, calibration, parent, child, port, extra_turns=0):
    """Require every alias excluded. Port columns use the calibration path and phase basis."""
    from .port_exclusion import exclude as test
    if calibration["status"] != "compatible" or not calibration["branches"]:
        return dict(status="unresolved", reason="no complete delay calibration", cases=[])
    frequencies = port["frequency_Hz"]
    if not (type(parent) is int and type(child) is int and 0 <= parent < child < len(frequencies)):
        raise ValueError("need ordered drive indices")
    # Enclose both the decimal and binary interpretations of the exact
    # input frequencies when forming the phase change.
    delta = F(str(frequencies[child]))-F(str(frequencies[parent]))
    binary = F(float(frequencies[child]))-F(float(frequencies[parent]))
    extra = F(str(extra_turns))
    if extra < 0:
        raise ValueError("negative phase allowance")
    cases = []
    for branch in calibration["branches"]:
        delays = list(map(F, branch["delay_s"]))
        allowance = extra+abs(binary-delta)*max(map(abs, delays))
        c, r = disk(delay_s=delays, separation_Hz=delta,
                    cap=port["hidden_input"][parent], extra_turns=allowance)
        result = test(**port, hidden_links=[(parent,child,c,r)])
        cases.append(dict(delay_s=branch["delay_s"], transfer=[c.real,c.imag],
                          radius=r, status=result["status"], witness=result["witness"]))
    status = "excluded" if all(row["status"] == "excluded" for row in cases) else "unresolved"
    return dict(status=status, cases=cases)
