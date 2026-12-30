"""Time-varying counter power at a measured mean ratio."""
from flint import arb, ctx

from .line_readback import render_force
from .line_segments import _reduce
from .radial_enclosure import _real


def factor(sine, drift):
    """Bound E[sqrt(X) sin(phi)], E[X]=1 and |X-1|<=drift."""
    if not 0 <= drift <= 1:
        raise ValueError("require a relative power deviation in [0,1]")
    # Concavity and the chord bound the mean square root. Its second
    # moment is exactly one. The sine second moment is at most one.
    lower = ((1+drift).sqrt()+(1-drift).sqrt())/2
    spread = ((1-lower**2).nonnegative_part()*(1-sine**2).nonnegative_part()).sqrt()
    return sine*lower.union(arb(1))+arb(0, spread)


def solve_bounds(*, ratios, sines, basis, drift, floor):
    if not ratios or len(ratios) != len(sines) or len(basis) != 2 or any(
            len(row) != len(ratios) for row in basis):
        raise ValueError("require aligned lines and two materials")
    terms = [factor(s, drift) for s in sines]
    values = [sum(a*(1-p)+b*p.nonnegative_part().sqrt()*z
                  for (a, b), p, z in zip(row, ratios, terms)) for row in basis]
    text, signs = render_force(values, floor)
    status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
    return dict(status=status, signs=signs, force_N=text)


def analyze(*, basis, frame, relative_limit, matched_power_weights,
            independent_phase_monitor, bits=224):
    """Power and phase monitors must both use the force integration weights."""
    if (frame.get("constant_power_ratio") is not False or matched_power_weights is not True
            or independent_phase_monitor is not True or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require variable power, matched weights and independent unit phase monitor")
    with ctx.workprec(bits):
        drift = _real(relative_limit)
        if not 0 <= drift <= 1:
            raise ValueError("invalid relative deviation")
        data = _reduce(basis=basis, bits=bits, marginals=True, **frame)
        if data["status"] != "bounded":
            return data
        result = solve_bounds(ratios=list(map(arb, data["power_ratio"])), sines=list(map(arb, data["imaginary"])),
                              basis=basis, drift=drift, floor=_real(frame["floor_N"]))
        return dict(data, **result, relative_limit=relative_limit)
