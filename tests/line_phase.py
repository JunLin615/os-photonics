"""Extra phase error in a linear nominal force."""
from flint import arb, ctx
from os_photonics.line_band import affine_cost, phase_cost

with ctx.workprec(224):
    args = dict(coefficients_N=[arb(0), arb(1)], remainder_N=arb(0),
                max_offset_rad=".4", error_rad=".02")
    cost = phase_cost(**args, rms_limit=".2")
    assert cost < phase_cost(**args)
    # Equal weights at t=±.2 with adversarial signs of the extra phase.
    shift = arb(".2")*(arb(".38").cos()-arb(".42").cos())/(2*arb(".4").cos())
    assert 0 < shift < cost
    try:
        phase_cost(**dict(args, max_offset_rad="1.6"))
    except ValueError:
        pass
    else:
        raise AssertionError("nominal cosine may vanish")

with ctx.workprec(224):
    setup = dict(coefficients_N=args["coefficients_N"], remainder_N=arb(0),
                 offset_rad=".1", excursion_rad=".3", mean_interval=[0, 0],
                 rms_limit=".2", error_rad=".02")
    improved = affine_cost(**setup)
    assert 0 < improved < cost
    assert affine_cost(**dict(setup, offset_rad=0, excursion_rad=0)) < improved
    for bad in (dict(mean_interval=[1, 0]), dict(rms_limit=2), dict(error_rad=-1)):
        try:
            affine_cost(**dict(setup, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
