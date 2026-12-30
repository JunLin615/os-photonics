"""Passive recovery of the synthetic continuous film after all heating stops."""


def dark_bound(*, initial_mK, rate_per_s, elapsed_ns, target_uK, radius_ppm=0,
               thickness_ppm=0, peak_K_s=0, on_ns=0, window_ns=1, bits=96):
    """Enclose signed temperature deviations from a fixed bath.

    At switch-off superpose a bounded initial deviation and the response
    from zero to an optional past film heating rate. The rate's spatial
    supremum in absolute value never exceeds peak_K_s. For a positive
    peak, this supremum divided by peak_K_s integrates to at
    most on_ns in every window_ns. Both sources cease at switch-off.
    """
    from flint import arb, ctx
    from .guided_optical_phase import thickness_factor
    values = (initial_mK, rate_per_s, elapsed_ns, target_uK, radius_ppm,
              thickness_ppm, peak_K_s, on_ns, window_ns, bits)
    if (any(type(x) is not int or x < 0 for x in values)
            or not rate_per_s or not target_uK or not window_ns or on_ns > window_ns
            or radius_ppm >= 10**6 or thickness_ppm >= 10**6 or bits < 64):
        raise ValueError("check nonnegative integer data, positive rate, target, window and precision")
    with ctx.workprec(bits):
        scale = arb(1, arb(radius_ppm)/10**6)
        depth = thickness_factor(thickness_ppm)
        if not scale > 0:
            return dict(status="unresolved_scale")
        rf = depth*arb('101e-9')/(arb('1.5')*arb('1e-8')*scale)
        cf = depth*arb('101e-9')*arb('1e-8')*1700000*scale
        rs, cs, rc = 100/scale, arb('1e-6')*scale, 10/scale
        r = arb(rate_per_s)
        u, v = (r*rf*cf).sqrt(), (r*rs*cs).sqrt()
        if not (0 < u < arb.pi()/2 and 0 < v < arb.pi()/2):
            return dict(status="unresolved_phase")
        flux = u*u.sin()/rf
        film = u.cos()
        support = film-rc*flux
        bath = support*v.cos()-rs*flux*v.sin()/v
        if not bath > 0:
            return dict(status="unresolved_boundary")
        # The response from each prior infinitesimal pulse is bounded
        # by a copy of the same profile scaled to dominate the film.
        def loss(ns):
            return -(-r*ns/10**9).expm1()
        pulse = peak_K_s*loss(on_ns)/(r*loss(window_ns)*film.lower())
        d = arb(initial_mK)/1000
        # For unit initial data T(t)1 is decreasing, so T(1/r)1 <=
        # r times its time integral. Majorize the integral by D times
        # the mode, using the support chord from the contact to zero.
        memory = cf*(rf/2+rc+rs)+cs*rs/2
        D = (memory/film).max(rs*(cs+cf)/support)
        direct = d/bath.lower()+pulse
        delayed = arb(1).exp()*(r*D.upper()).max(1)
        factor = delayed.min(1/bath.lower())
        prefactor = d*factor+pulse
        decay = (-r*elapsed_ns/10**9).exp()
        residual = d*(factor*decay).min(1)+pulse*decay
        target = arb(target_uK)/10**6
        if not (residual.is_finite() and prefactor.is_finite()):
            return dict(status="unresolved_numerical")
        if d+pulse <= target:
            wait = 0
        else:
            duration = (prefactor/target).log()*10**9/r
            if not duration.is_finite():
                return dict(status="unresolved_numerical")
            wait = max(0, int(duration.upper().ceil().unique_fmpz()))
        return dict(status="bounded", rate_per_s=rate_per_s, elapsed_ns=elapsed_ns,
                    minimum_profile=str(bath.lower()), pulse_K=str(pulse.upper()),
                    direct_prefactor_K=str(direct.upper()),
                    prefactor_K=str(prefactor.upper()), residual_K=str(residual.upper()),
                    sufficient_ns=wait)
