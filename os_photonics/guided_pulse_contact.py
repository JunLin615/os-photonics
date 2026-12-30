"""Return from prescribed support heating to the nonlinear 13AC pulse train."""
from .guided_illuminated import _gains
from .guided_pulse_admittance import surface
from .guided_pulse_cycle import cycle


def compare(*, peak_mW, on_ns, period_ns, iterations=8, segments=64, bits=96,
            modes=512):
    """Refine a certified periodic temperature envelope using signed contact energy."""
    from flint import arb, ctx
    if any(type(x) is not int or x <= 0 for x in (iterations, modes)):
        raise ValueError("require positive integer refinement and support mode counts")
    initial = cycle(period_ns=period_ns, peak_mW=peak_mW, on_ns=on_ns, lag_ns=0,
                    rate_per_s=20000, target_uK=1000, segments=segments, bits=bits)
    if initial["status"] != "unique_periodic":
        return dict(status="unresolved", initial=initial)
    with ctx.workprec(bits):
        total = _gains(segments, bits)[5]
        load = total*peak_mW/1000
        history = _history(arb(initial["rise_K"]).upper(), load, on_ns, period_ns,
                           iterations, modes, bits)
        if history is None:
            return dict(status="unresolved_support", initial=initial)
        return dict(status="bounded", initial=initial, history=history)


def _history(bound, load, on_ns, period_ns, iterations, modes, bits):
    from flint import arb
    # Upper film heat capacity in nJ/K, upper resistance to support in K/W.
    capacity = arb("1.717")*arb("1.005")**2
    resistance = (10+arb(101)*arb("1.005")/15)/arb(".995")
    support = bound
    history = []

    def ceil(x):
        return int(x.upper().ceil().unique_fmpz())

    for _ in range(iterations):
        power = ceil(1000*bound*arb("1.005")/10)
        energy = (load*on_ns+capacity*bound).upper()
        width = min(period_ns, ceil(1000*energy/power)) if power else 0
        row = surface(resistance_K_W=101, capacity_nJ_K=994, peak_mW=power,
                      period_ns=period_ns, on_ns=width, after_ns=0,
                      modes=modes, bits=bits)
        if row["status"] != "bounded":
            return None
        support = min(support, arb(row["rise_K"]).upper())
        bound = min(bound, (support+load*resistance).upper())
        history.append(dict(contact_mW=power, energy_nJ=str(energy), width_ns=width,
                            support_K=str(support), stack_K=str(bound)))
    return history


def invariant(*, peak_mW, on_ns, period_ns, iterations=8, segments=64, bits=96,
              modes=512):
    """Test the periodic map using two independent positive source envelopes."""
    from flint import arb, ctx
    if any(type(x) is not int or x <= 0 for x in (iterations, modes)):
        raise ValueError("require positive integer refinement and support mode counts")
    original = cycle(period_ns=period_ns, peak_mW=peak_mW, on_ns=on_ns, lag_ns=0,
                     rate_per_s=20000, target_uK=1000, segments=segments, bits=bits)
    if "rise_K" not in original:
        return dict(status="unresolved", original=original)
    with ctx.workprec(bits):
        gains = _gains(segments, bits)
        loads = (gains[5], sum(gains[4]))
        heat, difference = (
            _history(arb(original[key]).upper(), peak_mW*total/1000, on_ns,
                     period_ns, iterations, modes, bits)
            for key, total in zip(("rise_K", "ratio"), loads))
        if heat is None or difference is None:
            return dict(status="unresolved_support", original=original)
        inside = arb(heat[-1]["stack_K"]) < 20
        contracts = arb(difference[-1]["stack_K"]) < 1
        return dict(status="unique_periodic" if inside and contracts else "unresolved",
                    in_box=bool(inside), contracts=bool(contracts), original=original,
                    temperature=heat, per_kelvin=difference)
