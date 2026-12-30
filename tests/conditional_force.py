"""Independent Bessel classes and numerical derivative checks of Taylor jets."""
import json
from decimal import Decimal
import subprocess
import sys
from flint import arb, acb, ctx

from os_photonics.conditional_force import coefficients, jet, upper


def reference(x, n, l, electric):
    def wave(z, m, irregular=False):
        nu = arb(m)+arb(1)/2
        f = -z.bessel_y(nu) if irregular else z.bessel_j(nu)
        return (arb.pi()*z/2).sqrt()*f

    z = n*x
    p = n*n if electric else 1
    f = (z*wave(z, l-1)/wave(z, l)-l)/p+l
    a, b = [f*wave(x, l, flag)-x*wave(x, l-1, flag) for flag in (False, True)]
    return a/(a-acb(0, 1)*b)


with ctx.workprec(224):
    x, dx = arb("1.67"), arb(".0003")
    n, dn = acb("1.5", ".01"), acb(".0001", "-.0001")
    epsilon = arb("1e-12")
    rows = coefficients(jet(x, dx), jet(n, dn), 12)
    for l in (1, 2, 7, 12):
        for j, row in enumerate(rows[l-1]):
            minus, exact, plus = [reference(x+t*dx, n+t*dn, l, j == 0)
                                  for t in (-epsilon, 0, epsilon)]
            assert row[0].overlaps(exact)
            assert abs(row[1]-(plus-minus)/(2*epsilon)) < arb("1e-30")
            assert abs(row[2]-(plus+minus-2*exact)/(2*epsilon**2)) < arb("1e-30")

raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                               "--python-example", "slit_direction"])
q = json.loads(raw, parse_float=Decimal)
q["multiplier_N"] = "7.851853078648877e-19"
assert upper(**q)["negative"]
assert not upper(**dict(q, multiplier_N=0))["negative"]
for change in (dict(multiplier_N=-1), dict(study=dict(q["study"], offset_links=None)),
               dict(study=dict(q["study"], differential_gain=-1))):
    try:
        upper(**dict(q, **change))
    except ValueError:
        pass
    else:
        raise AssertionError("accepted invalid projection")

# At equal incident powers the force scales with cos(phase error).
from os_photonics.conditional_force import calc
from copy import deepcopy
with ctx.workprec(192):
    nominal = deepcopy(q)
    nominal["common_phase_deg"] = ".01"
    nominal["common_amplitude_error"] = 0
    lam = arb(q["multiplier_N"])
    raw = calc(nominal, lam, [4], False)[0][1].real
    assert abs(raw) > arb("1e-30")
    pure = calc(nominal, arb(0), [4], False)[0]
    assert 0 in pure[1].real
    assert pure[2].real.overlaps(-pure[0].real*(arb.pi()/18000)**2/2)
    point = upper(**nominal)
    nominal["common_phase_deg"] = 0
    base = upper(**nominal)
    assert point["terms_N"]["linear"].overlaps(base["terms_N"]["linear"]+abs(raw))

# Intensity imbalance has a linear contribution even at quadrature.
with ctx.workprec(192):
    q["common_phase_deg"] = 0
    q["common_amplitude_error"] = ".0001"
    response = calc(q, arb(0), [5], False)[0]
    forward = dict(q, counter=[0, 0])
    single = calc(forward, arb(0), [], False)[0]
    width = arb(".0001")
    assert response[1].real.overlaps(width*(response[0].real-2*single[0].real))
    assert response[2].real.overlaps(-width**2*single[0].real)

# An omitted or zero slope leaves the original domain. New model fields
# cannot silently enter the uniform-slit proof.
for change in ({"slit_slope": ".01"}, {"slope_error": ".01"}, {"new_shape": 1}):
    try:
        upper(**dict(q, study=dict(q["study"], **change)))
    except ValueError:
        pass
    else:
        raise AssertionError("unsupported slit model accepted")
assert upper(**dict(q, study=dict(q["study"], slit_slope=0, slope_error=0)))["upper_N"].is_finite()
