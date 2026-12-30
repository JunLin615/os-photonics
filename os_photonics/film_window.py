"""Heat-conditioned moment extrema for a common partial-coherence sector."""
from math import acos, atan2, cos, degrees, fsum, hypot, pi, radians, sin

from . import solve
from .film_loads import _finite, _vector, film_loads


def _value(form, x, y):
    a, b, c = form
    return fsum((a, b*x, c*y))


def _candidates(heat, moment, radius, phase, band):
    # All possible extrema on each arc and radial segment. Also intersect
    # the zero moment line to detect gaps containing the origin.
    lo, hi = map(radians, phase)
    lines = [(moment, 0.)] + [(heat, h) for h in band]
    for r in radius:
        yield r, lo, None
        yield r, hi, None
        angles = []
        for _, b, c in (moment, heat):
            angle = atan2(c, b)
            angles.extend(((angle, None), (angle+pi, None)))
        for form, v in lines:
            a, b, c = form
            scale = r*hypot(b, c)
            if scale and abs(v-a) <= scale:
                angle = atan2(c, b)
                delta = acos((v-a)/scale)
                target = v if form is heat else None
                angles.extend(((angle+delta, target), (angle-delta, target)))
        for angle, target in angles:
            angle = lo + (angle-lo) % (2*pi)
            if angle <= hi:
                yield r, angle, target
    for angle in (lo, hi):
        for form, v in lines:
            a, b, c = form
            slope = b*cos(angle)+c*sin(angle)
            if slope:
                r = (v-a)/slope
                if radius[0] <= r <= radius[1]:
                    yield r, angle, v if form is heat else None
    a, b, c = heat
    d, e, f = moment
    det = b*f-c*e
    if det:
        for h in band:
            x, y = ((h-a)*f+c*d)/det, (-b*d-e*(h-a))/det
            r = hypot(x, y)
            angle = lo + (atan2(y, x)-lo) % (2*pi)
            if radius[0] <= r <= radius[1] and angle <= hi:
                yield r, angle, h


def _gamma(radius, angle):
    x, y = radius*cos(angle), radius*sin(angle)
    if hypot(x, y) > 1:
        x, y = x*(1-3e-16), y*(1-3e-16)
    return [x, y]


def film_window(*, source, patches, axis, origin_m, degree, phase_deg, heat_W=None, run=solve):
    """Compute signed and nearest-zero axial moment under a total heat window."""
    if not _vector(axis, 3) or abs(hypot(*axis)-1) > 1e-12 or not _vector(origin_m, 3):
        raise ValueError("supply a unit moment axis and origin in bench metres")
    if (not _vector(degree, 2) or not 0 <= degree[0] <= degree[1] <= 1
            or not _vector(phase_deg, 2) or not -360 <= phase_deg[0] <= 360
            or not 0 <= phase_deg[1]-phase_deg[0] <= 360):
        raise ValueError("supply a degree interval and unwrapped phase sector")
    if heat_W is not None and (not _vector(heat_W, 2) or not 0 <= heat_W[0] <= heat_W[1]):
        raise ValueError("supply an ordered nonnegative total heat interval")
    if not isinstance(patches, (tuple, list)) or not patches:
        raise ValueError("supply patches with phase offsets")
    specs = []
    for p in patches:
        q = dict(p)
        offset = q.pop("phase_offset_deg", 0)
        if "gamma" in q or not _finite(offset) or abs(offset) > 360:
            raise ValueError("replace gamma by a phase offset in degrees within one turn")
        specs.append((q, radians(offset)))

    def replay(r, theta):
        inputs = [dict(p, gamma=_gamma(r, theta+offset)) for p, offset in specs]
        loads = film_loads(source=source, patches=inputs, run=run)
        moments = []
        for point, force in zip(loads["force"]["points_m"], loads["force"]["forces_N"]):
            lever = [v-o for v, o in zip(point, origin_m)]
            moments.extend(axis[i]*(lever[j]*force[k]-lever[k]*force[j])
                           for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
        return dict(degree=r, phase_deg=degrees(theta), moment_Nm=fsum(moments),
                    heat_W=loads["heat"]["total_W"], loads=loads)

    probes = [replay(1, j*pi/2) for j in range(4)]
    center = replay(0, 0)

    def form(key):
        a, b, c, d = [row[key] for row in probes]
        return [center[key], (a-c)/2, (b-d)/2]

    heat, moment = form("heat_W"), form("moment_Nm")
    band = () if heat_W is None else heat_W
    rows, unconstrained = [], []
    for r, theta, target in _candidates(heat, moment, degree, phase_deg, band):
        x, y = _gamma(r, theta)
        h = _value(heat, x, y) if target is None else target
        if target is None:
            unconstrained.append(h)
        rows.append((h, _value(moment, x, y), r, theta))
    span = [min(unconstrained), max(unconstrained)]
    report = dict(source=source, heat_form_W=heat, moment_form_Nm=moment,
                  unconditioned_heat_W=span, requested_heat_W=heat_W)
    scale = fsum(p["front_W"]+p["rear_W"] for p in patches)
    pad = 64*2**-52*scale
    if band:
        gap = max(span[0]-band[1], band[0]-span[1])
        if gap > 0:
            return dict(report, status="incompatible" if gap > pad else "unresolved")
        # A numerically flat heat signal cannot locate a phase at its noise floor.
        if 0 < hypot(*heat[1:]) <= pad and min(abs(v-heat[0]) for v in band) <= pad:
            return dict(report, status="unresolved")
        rows = [row for row in rows if band[0] <= row[0] <= band[1]]
    if not rows:
        return dict(report, status="unresolved")
    rows.sort(key=lambda row: row[1])
    for name, (h, m, r, theta) in (("minimum", rows[0]), ("maximum", rows[-1]),
                                   ("nearest_zero", min(rows, key=lambda row: abs(row[1])))):
        sample = replay(r, theta)
        value = sample["heat_W"]
        sample.update(heat_residual_W=value-h, moment_residual_Nm=sample["moment_Nm"]-m,
                      heat_violation_W=max(0., band[0]-value, value-band[1]) if band else 0.)
        report[name] = sample
    mismatch = max(abs(report[key]["heat_residual_W"])
                   for key in ("minimum", "maximum", "nearest_zero"))
    arm = max(hypot(*(x-o for x, o in zip(p["point_m"], origin_m))) for p in patches)
    torque_error = max(abs(report[key]["moment_residual_Nm"])
                       for key in ("minimum", "maximum", "nearest_zero"))
    ok = mismatch <= pad and torque_error <= 2*pad*arm/299792458
    return dict(report, status="computed" if ok else "unresolved")
