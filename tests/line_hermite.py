"""Sharp third moments on [-1,1] at zero centroid."""
from flint import arb, ctx
from os_photonics.line_band import hermite

with ctx.workprec(224):
    # t^3=(3T1+T3)/4. At E[t²]<=1/4 the extreme is 3/16
    # using masses 1/5 at 1 and 4/5 at -1/4, or reflection.
    args = dict(mean_limit=0, rms_limit=".5", remainder_N=arb(0))
    for sign in (1, -1):
        coeff = [arb(i)*sign/4 for i in (0, 3, 0, 1)]
        result = hermite(coefficients_N=coeff, **args)
        force = result["force_N"]
        assert force.contains(arb(3)/16) and force.contains(-arb(3)/16)
        assert abs(force) < arb(".187501")
        assert hermite(coefficients_N=coeff+[arb(1)], **args)["status"] == "unresolved"
