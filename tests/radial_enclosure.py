"""Uniform interior transfer, symmetry limits and fail-closed checks."""
from flint import arb, acb, ctx
from os_photonics.radial_enclosure import enclose, _terms

with ctx.workprec(192):
    x = arb.pi()*2*arb("142.08")/532
    n = acb("1.5", ".01")
    # Independent cylindrical Bessel functions at the outer boundary.
    def radial(z, l, irregular=False):
        nu = arb(l)+arb(1)/2
        f = -z.bessel_y(nu) if irregular else z.bessel_j(nu)
        return (arb.pi()*z/2).sqrt()*f

    for l, row in enumerate(_terms(x, n, n, 8, 16, 56), 1):
        y = radial(n*x, l)
        dy = n*x*radial(n*x, l-1)-l*y
        for p, value in zip((n*n, 1), row):
            a, b = [(dy/p+l*y)*radial(x, l, flag)-x*y*radial(x, l-1, flag)
                    for flag in (False, True)]
            exact = a/(a-acb(0, 1)*b)
            assert value.overlaps(exact)
            assert value.rad() < arb("1e-17")

args = dict(radius_nm="142.08", wavelength_nm=532, irradiance_W_m2=1000,
            core=(1, 0), edge=(1, 0), counter=(0, 1))
prec = ctx.prec
vacuum = enclose(**args)
assert ctx.prec == prec
assert 0 in vacuum["force_N"] and 0 in vacuum["spin_torque_Nm"]
even = enclose(**dict(args, core=("1.5", 0), edge=("1.7", 0), counter=(1, 0)))
assert 0 in even["force_N"] and 0 in even["spin_torque_Nm"]
for changes in (dict(core=(".5", ".5")), dict(edge=(10, 0)), dict(radius_nm=142.08)):
    try:
        enclose(**dict(args, **changes))
    except (ArithmeticError, ValueError):
        assert ctx.prec == prec
    else:
        raise AssertionError("accepted invalid or unresolved case")

# With a true radius interval use a regular power series to avoid
# cancellation in the upward recurrence at high orders.
with ctx.workprec(192):
    from os_photonics.radial_enclosure import _regular
    z = acb(arb("1.3", ".0001"), ".01")
    waves = _regular(z, 10)
    for l, ball in enumerate(waves):
        for re in ("1.2999", "1.3000", "1.3001"):
            assert ball.contains(radial(acb(re, ".01"), l))
q = dict(args, core=("1.5", ".01"), edge=("1.51", ".01"))
wide = enclose(**q, radius_error_nm=".00001")
for radius in ("142.07999", "142.08001"):
    sample = enclose(**dict(q, radius_nm=radius))
    for key in ("force_N", "spin_torque_Nm"):
        assert wide[key].contains(sample[key])
