"""Construct extremizers under the two scalar moment constraints."""
from fractions import Fraction as F
from flint import arb, ctx
from os_photonics.line_power_motion import sharp_factor, _sharp_upper


def witness(s, d, direction):
    p = (1+direction*s)/2
    # Fill the low end of the power range with negative signed mass,
    # up to half the population. Spread remaining power uniformly on +.
    low = min(1-p, F(1, 2))
    high = 1-p-low
    rest = 1-low*(1-d)-high*(1+d)
    atoms = [(low, -direction, 1-d), (high, -direction, 1+d)]
    if p:
        atoms.append((p, direction, rest/p))
    assert all(w >= 0 and abs(x-1) <= d for w, sign, x in atoms)
    assert sum(w*x for w, sign, x in atoms) == 1
    assert sum(w*sign for w, sign, x in atoms) == s
    return sum(arb(str(w))*sign*arb(str(x)).sqrt() for w, sign, x in atoms)


with ctx.workprec(224):
    for d in map(F, ["0", ".01", ".5", "1"]):
        for j in range(-16, 17):
            s = F(j, 16)
            v = sharp_factor(arb(str(s)), arb(str(d)))
            for direction, end in [(-1, v.lower()), (1, v.upper())]:
                target = witness(s, d, direction)
                value = direction*_sharp_upper(arb(str(direction*s)), arb(str(d)))
                assert value.overlaps(target) and v.overlaps(target)
                # Arb stores a ball radius with about 30 bits of precision.
                assert abs(end-target) < arb("1e-8")
