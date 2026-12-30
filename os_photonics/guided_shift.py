"""Shifted two-layer heat kernel for common-drive 13AC film recovery."""
from functools import lru_cache

from .guided_illuminated import _gains, existence


@lru_cache(maxsize=16)
def _kernel(rate_per_s, bits):
    """Bound G_r(x,y) by base + slope*y for y from film rear to front."""
    from flint import arb
    from .guided_optical_phase import thickness_factor
    scale = arb(1, arb(5)/1000)
    depth = thickness_factor(5000)
    rf, cf = depth*101/(15*scale), depth*arb("1.717e-9")*scale
    rs, cs, rc = 100/scale, arb("1e-6")*scale, 10/scale
    u, v = (rate_per_s*rf*cf).sqrt(), (rate_per_s*rs*cs).sqrt()
    if not (0 < u < arb.pi()/2 and 0 < v < arb.pi()/2):
        return None
    flux = u*u.sin()/rf
    contact = u.cos()-rc*flux
    bath = contact*v.cos()-rs*flux*v.sin()/v
    if not bath > 0:
        return None
    factor = (1/bath).upper()
    base = ((rs*v.sin()/v+rc*v.cos())*factor).upper()
    slope = (rf*v.cos()*factor).upper()
    return factor, base, slope


def recovery(*, initial_mK, peak_mW, rate_per_s, segments=64, bits=96):
    """Compare the shifted-kernel test with the original capacity estimate."""
    from flint import arb, ctx
    original = existence(initial_mK=initial_mK, peak_mW=peak_mW,
                         rate_per_s=rate_per_s, segments=segments, bits=bits)
    with ctx.workprec(bits):
        kernel = _kernel(rate_per_s, bits)
        if kernel is None or "in_box" not in original["recovery"]:
            return dict(status="unresolved", original=original)
        factor, base, slope = kernel
        cells = _gains(segments, bits)[4]
        gain = sum((base+slope*j/segments)*a for j, a in enumerate(cells, 1))
        ratio = gain*peak_mW/1000
        if not ratio.is_finite():
            return dict(status="unresolved_numerical", original=original)
        contracts = bool(ratio < 1)
        decay = contracts and original["status"] == "unique_mild"
        return dict(status="decay" if decay else "unresolved", original=original,
                    conditional_decay=contracts, shifted_ratio=str(ratio.upper()),
                    base_K_W=str(base), slope_K_W=str(slope), initial_factor=str(factor),
                    multiplier=str((factor/(1-ratio)).upper()) if decay else None)
