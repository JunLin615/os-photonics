"""Bound common angular registration for a coherent radial slit receiver."""
from math import cos, radians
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
        angle = float(_real(row["angle_deg"]))
        error = float(_real(row["error"]))
        if error < 0 or angle+lo < half or angle+hi > 180-half:
            raise ValueError("negative error or shifted slit outside polar range")
        _pair(row["observed"])
        coeff = [complex(*_pair(z)) for z in slit["cosine"][row["channel"]]]
        if not 2 <= len(coeff) <= 17:
            raise ValueError("expected order 1–16")
        slope = radians(sum(m*abs(z) for m,z in enumerate(coeff)))
        rows.append((angle, coeff, row["observed"], error, cap*slope))

    pending = [(lo,hi)]
    tested = 0
    while pending and tested < budget:
        a,b = pending.pop()
        x = (a+b)/2
        tested += 1
        point, relaxed = [prior], [prior]
        for angle,coeff,observed,error,slope in rows:
            theta = radians(angle+x)
            value = sum(z*cos(m*theta) for m,z in enumerate(coeff))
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
