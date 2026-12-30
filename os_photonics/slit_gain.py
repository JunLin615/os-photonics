"""Bound common angular registration for a coherent radial slit receiver."""
from math import cos, sin, radians
from .complex_gain import _disk, _witness, _pair, _real


def search(*, slit, channels, gain_center, gain_error, offset_deg, budget=512):
    """Find one common gain and pointing offset, or preserve unresolved boxes."""
    prior = _disk([1,0], gain_center, gain_error)
    half = float(_real(slit["half_width_deg"]))
    lo,hi = map(float, map(_real, offset_deg))
    if not (0 <= half <= 90 and lo <= hi and type(budget) is int and budget > 0
            and 1 <= len(channels) <= 32):
        raise ValueError("expected finite slit, positive budget and 1–32 channels")
    cap = abs(complex(*gain_center))+gain_error
    rows = []
    for row in channels:
        model = row.get("slit", slit)
        if _real(model["half_width_deg"]) != _real(half):
            raise ValueError("use one common slit width")
        angle = float(_real(row["angle_deg"]))
        error = float(_real(row["error"]))
        if error < 0 or angle+lo < half or angle+hi > 180-half:
            raise ValueError("negative error or shifted slit outside polar range")
        _pair(row["observed"])
        coeff = [complex(*_pair(z)) for z in model["cosine"][row["channel"]]]
        if not 2 <= len(coeff) <= 17:
            raise ValueError("expected order 1–16")
        odd = [0j]*len(coeff)
        if "sine" in model:
            odd = [complex(*_pair(z)) for z in model["sine"][row["channel"]]]
            if len(odd)!=len(coeff):
                raise ValueError("inconsistent slit series")
        slope = radians(sum(m*(abs(z)+abs(odd[m])) for m,z in enumerate(coeff)))
        rows.append((angle, coeff, odd, row["observed"], error, cap*slope))

    pending = [(lo,hi)]
    tested = 0
    while pending and tested < budget:
        a,b = pending.pop()
        x = (a+b)/2
        tested += 1
        point, relaxed = [prior], [prior]
        for angle,coeff,odd,observed,error,slope in rows:
            theta = radians(angle+x)
            value = sum(z*cos(m*theta)+odd[m]*sin(m*theta) for m,z in enumerate(coeff))
            prediction = [value.real, value.imag]
            point.append(_disk(prediction, observed, error))
            relaxed.append(_disk(prediction, observed, error+slope*max(x-a,b-x)))
        gain = _witness(point, average=True)
        if gain is not None:
            return dict(status="not_excluded", offset_deg=x, gain=gain, tested=tested)
        if _witness(relaxed) is None:
            continue
        if x == a or x == b:
            pending.append((a,b))
            break
        pending.extend([(a,x),(x,b)])
    return dict(status="unresolved" if pending else "excluded", remaining_deg=pending, tested=tested)


def mirrored_floor(*, slit, channel, pairs, offset_limit_deg, gain_cap, drift_deg=0):
    """Lower bound on the largest error for two mirrored ±i measurements.

    Supply the +i slit and two rows of observed +i direct and −i mirror
    amplitudes. The absolute pointing error in each exposure is bounded by
    offset_limit_deg, their difference by drift_deg. See radialsphere.md.
    """
    if "sine" in slit:
        raise ValueError("mirrored_floor requires a symmetric slit")
    limit = float(_real(offset_limit_deg))
    cap = float(_real(gain_cap))
    drift = float(_real(drift_deg))
    half = float(_real(slit["half_width_deg"]))
    if (channel not in ("S1","S2") or len(pairs) != 2 or limit < 0
            or cap < 0 or drift < 0 or half < 0):
        raise ValueError("expected two pairs, one component and nonnegative bounds")
    coeff = [complex(*_pair(z)) for z in slit["cosine"][channel]]
    if not 2 <= len(coeff) <= 17:
        raise ValueError("expected order 1–16")
    align = 1j if channel == "S1" else -1j
    rows = []
    for row in pairs:
        angle = float(_real(row["angle_deg"]))
        if angle < half+limit or angle > 180-half-limit:
            raise ValueError("shifted slit outside polar range")
        target = (complex(*_pair(row["direct"])) + align*complex(*_pair(row["mirror"])))/2
        terms = [z*cos(m*radians(angle)) for m,z in enumerate(coeff)]
        curvature = sum(m*m*abs(z) for m,z in enumerate(terms))
        slope = sum(m*abs(z) for m,z in enumerate(coeff))
        motion = cap*(curvature*radians(limit)**2+slope*radians(min(drift,2*limit)))/2
        rows.append((sum(terms),target,motion))
    (a,u,du),(b,v,dv) = rows
    if abs(a)+abs(b) == 0:
        return max(0.,abs(u)-du,abs(v)-dv)
    return max(0., (abs(a*v-b*u)-abs(a)*dv-abs(b)*du)/(abs(a)+abs(b)))
