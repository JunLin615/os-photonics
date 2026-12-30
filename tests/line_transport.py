"""Spectral transport under polynomial responses and a uniform tail."""
from flint import arb, ctx
from os_photonics.line_monitor import transport_cost

with ctx.workprec(224):
    # Move a point mass at t=-1 uniformly onto [-1,-1+2d].
    # Then E[T2] changes by -4d+8d²/3 while E[T1] changes by d.
    for d in ("0", ".002", ".05", ".5"):
        delta = arb(d)
        slope = transport_cost(coefficients_N=[arb(1), arb(1)], normalized_distance=d)
        assert abs(slope-delta) < arb("1e-60")
        quadratic = transport_cost(coefficients_N=[arb(0), arb(0), arb(1)],
                                   normalized_distance=d)
        assert arb(0, quadratic).contains(-4*delta+8*delta**2/3)
    assert transport_cost(coefficients_N=[arb(0), arb(0), arb(1)], normalized_distance=2) == 2
    for invalid in ("-.01", "2.1", "nan"):
        try:
            transport_cost(coefficients_N=[arb(1)], normalized_distance=invalid)
        except ValueError:
            continue
        raise AssertionError(invalid)

from os_photonics.line_monitor import replay

base = dict(dark_counts=[20, 30], dark_duration_ratio=1, efficiency_error=0, red_gain=[1, 1],
            split_error=0, stationary=True, stable_dark=True, linear_poisson=True,
            unsaturated=True, power_response=True)
frame = dict(source="synthetic", kind="synthetic", alpha=.005, same_spectrum=True,
             calibrated_support=True, linear=dict(base, counts=[50000020, 50000030]),
             quadratic=dict(base, counts=[25000020, 75000030]),
             cubic=dict(base, counts=[50000020, 50000030]), floor_N=0)
# P(t)=t³, monitored at ±1/2 equally. Shift both points by 1/10.
with ctx.workprec(224):
    row = dict(coefficients_N=[arb(i)/4 for i in (0, 3, 0, 1)], remainder_N=arb(".001"))
    target = arb(".076")+arb(0, arb(".001"))
    prior = replay(basis=[row]*2, **frame)
    new = replay(basis=[row]*2, **frame, normalized_distance=".1")
    assert not arb(prior["force_N"][0]).overlaps(target)
    assert arb(new["force_N"][0]).contains(target)
