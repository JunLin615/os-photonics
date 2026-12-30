"""Common-drive startup with separate support and film memory bounds."""
from .guided_pulse_contact import invariant
from .guided_pulse_cycle import cycle
from .guided_shift import _kernel


def startup(*, period_ns, on_ns, peak_mW, rate_per_s, target_uK, iterations=8,
            segments=64, bits=96, modes=512):
    """Sufficient periods from bath to uniform agreement with a periodic solution."""
    from flint import arb, ctx
    case = dict(period_ns=period_ns, on_ns=on_ns, peak_mW=peak_mW,
                segments=segments, bits=bits)
    prior = cycle(**case, lag_ns=0, rate_per_s=rate_per_s, target_uK=target_uK)
    comparison = invariant(**case, iterations=iterations, modes=modes)
    row = dict(status="unresolved", original=prior, sufficient_cycles=None)
    if comparison["status"] != "unique_periodic":
        return row
    with ctx.workprec(bits):
        rise = arb(comparison["temperature"][-1]["stack_K"]).upper()
        target = arb(target_uK)/10**6
        row.update(rise_K=str(rise), status="unique_periodic")
        if rise <= target:
            row["sufficient_cycles"] = 0
            return row
        kernel = _kernel(rate_per_s, bits)
        if kernel is None:
            return row
        factor, base, slope = kernel
        steady = comparison["per_kelvin"][-1]
        stack = arb(steady["stack_K"]).upper()
        support = arb(steady["support_K"]).upper()
        excess = (stack-support).max(0)
        capacity = arb("1.717e-9")*arb("1.005")**2
        ratio = (stack + (factor-1)*support
                 + rate_per_s*capacity*(base+slope)*excess).upper()
        row.update(contact_ratio=str(ratio), uniform_ratio=str((stack*factor).upper()))
        if "shifted_ratio" in prior:
            ratio = min(ratio, arb(prior["shifted_ratio"]).upper())
        row.update(shifted_ratio=str(ratio))
        if ratio < 1:
            prefactor = (factor*rise/(1-ratio)).upper()
            cycles = (prefactor/target).log()*10**9/(rate_per_s*period_ns)
            if cycles.is_finite():
                row.update(startup_K=str(prefactor),
                           sufficient_cycles=max(0, int(cycles.upper().ceil().unique_fmpz())))
        return row
