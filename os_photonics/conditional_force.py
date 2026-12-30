"""Uniform radial Taylor coefficients via continued fractions and ball arithmetic."""
from decimal import Decimal

from flint import acb, acb_series, arb, ctx
from .radial_enclosure import _angular_series, _tail, _real


def jet(a, b=0):
    return acb_series([a, b], 3)


def conjugate(v):
    return acb_series([v[j].conjugate() for j in range(3)], 3)


def ratios(z, order):
    if not sum(abs(z[j]) for j in range(3)) < 4:
        raise ValueError("ratio disk requires |z|<4")
    # For |z|<=4 the normalized regular series at l=31,32 differs
    # from one by <= exp(8/65)-1. The ratio has magnitude < 1/8.
    # Cauchy on the unit disk also covers its Taylor coefficients.
    b = arb(0, arb(1)/8)
    r = acb_series([acb(b, b)]*3, 3)
    result = []
    for j in range(31, 0, -1):
        r = z/(2*j+1-z*r)
        if j <= order:
            result.append(r)
    return result[::-1]


def coefficients(x, n, order):
    z = x*n
    psi = x.sin()
    prev, chi = x.cos(), x.cos()/x+x.sin()
    result = []
    for l, (u, v) in enumerate(zip(ratios(x, order), ratios(z, order)), 1):
        row = []
        for p in (n*n, jet(1)):
            f = (z/v-l)/p+l
            a = psi*(f*u-x)
            b = f*chi-x*prev
            row.append(a/(a-acb(0, 1)*b))
        psi *= u
        prev, chi = chi, (2*l+1)*chi/x-prev
        result.append(row)
    return result


def drive(rows, z):
    return [(a*(1+(-1)**j*z), b*(1-(-1)**j*z)) for j, (a,b) in enumerate(rows)]


def force(rows, z, k, I):
    terms = drive(rows, z)
    moment = jet(0)
    ext = jet(0)
    scatter = arb(0)
    for l, (a, b) in enumerate(terms, 1):
        ext += (2*l+1)*((a+b)-(-1)**(l+1)*conjugate(z)*(a-b))/2
        moment += (2*l+1)*(a*conjugate(b))/(l*(l+1))
        if l < len(terms):
            c, d = terms[l]
            moment += l*(l+2)*(a*conjugate(c)+b*conjugate(d))/(l+1)
        scatter += 2*arb.pi()*(2*l+1)/k**2*(abs(a[0])**2+abs(b[0])**2)
    return (ext-moment)*(4*arb.pi()/k**2*I/10**18/299792458), scatter



def value(x):
    return _real(str(x) if isinstance(x, Decimal) else x)


def pair(data):
    a, b = data
    return acb(value(a), value(b))


def calc(q, lam, axes, wide):
    velocity = axes if isinstance(axes, dict) else dict.fromkeys(axes, 1)
    s = q["study"]
    k = 2*arb.pi()/value(s["wavelength_nm"])
    dr = value(s["radius_error_nm"])
    dn = value(s["index_radius"])
    dt = value(s["offset_limit_deg"])
    extra = value(s["differential_offset_deg"])
    r = value(s["radius_nm"])
    n = pair(s["n"])
    if "_index_patch" in q:
        shift, scale = q["_index_patch"]
        n += shift*dn
        dn *= scale
    if wide:
        r += arb(0, dr)
        n += acb(arb(0, dn), arb(0, dn))
    x = jet(r*k, k*dr*velocity.get(0, 0))
    index = jet(n, dn*acb(velocity.get(1, 0), velocity.get(2, 0)))
    angle = jet(arb(90, dt+extra) if wide else arb(90), dt*velocity.get(3, 0))
    order = s["max_order"]
    terms = coefficients(x, index, order)
    I = value(q["irradiance_W_m2"])
    z = pair(q["counter"])
    limit = value(q["common_phase_deg"])*arb.pi()/180
    angle_error = jet(arb(0, limit) if wide else 0, limit*velocity.get(4, 0))
    amplitude = value(q["common_amplitude_error"])
    ratio = jet(arb(1, amplitude) if wide else 1, amplitude*velocity.get(5, 0))
    phasor = ratio*(acb(0, 1)*angle_error).exp()
    f, scatter = force(terms, phasor*z, k, I)
    # Bound every omitted mode with the largest allowed reverse amplitude.
    tail, _, amp = _tail(k*r,k,n,n,z*(1+amplitude),order,scatter)
    rad = arb.pi()/180
    slope = None
    if "_tilt" in q:
        center, width = q["_tilt"]
        shift = jet(arb(0, width) if wide else 0, width*velocity.get(6, 0))
        slope = center+shift
        angle -= shift*value(s["slit_half_deg"])/3
    weights = [jet(1)]
    for m in range(1, order+1):
        h = rad*m*value(s["slit_half_deg"])
        phase = angle*(m*rad)
        sinc = h.sin()/h
        kernel = phase.cos()*sinc
        if slope is not None:
            kernel += slope*phase.sin()*((h.cos()-sinc)/h)
        weights.append(kernel)
    groups = {}
    readings = s["readings"]
    norm = sum(abs(pair(row["weight"])) for row in readings)
    signal = jet(0)
    individual = []
    for row in readings:
        series = _angular_series(drive(terms, phasor*pair(row["counter"])))
        component = series[("S1","S2").index(row["channel"])]
        S = sum(c*w for c,w in zip(component,weights))
        w = pair(row["weight"])/norm
        individual.append(S*w)
        signal += w*(S-pair(row["observed"]))
        group = row["group"]
        groups[group] = groups.get(group,jet(0))+w*S
    return f+lam*signal, groups, individual, tail*I/10**18/299792458, amp


def _budget(q, lam):
    s = q["study"]
    dimensions = [0, 1, 2, 3]
    if value(q["common_phase_deg"]) > 0:
        dimensions.append(4)
    if value(q["common_amplitude_error"]) > 0:
        dimensions.append(5)
    nominal = [calc(q,lam,[j],False) for j in dimensions]
    ranges = [calc(q,lam,[j],True) for j in dimensions]
    base, groups, indiv, _, _ = nominal[0]
    _, _, _, tail, amp = ranges[0]
    gradient = [v[0][1].real for v in nominal]
    linear = abs(gradient[0])+(gradient[1]**2+gradient[2]**2).sqrt()+sum(map(abs, gradient[3:]))
    diag = [v[0][2].real for v in ranges]
    curvature = sum(abs(c) for c in diag)
    for a, i in enumerate(dimensions):
        for b, j in enumerate(dimensions[:a]):
            both = calc(q, lam, [i, j], True)[0][2].real
            curvature += abs(both-diag[a]-diag[b])
    gain = value(s["gain_error"])
    diff = value(s["differential_gain"])
    ratio = value(s["differential_offset_deg"])/value(s["offset_limit_deg"])
    # Changes to each grouped phasor on a common path.
    g = gain*sum(abs(v[0])+sum(abs(r[1][key][1]) for r in ranges) for key,v in groups.items())
    # Independent angle drift, then independent relative gain.
    drift = ratio*sum(abs(v[1]) for v in ranges[3][2])
    magnitude = sum(abs(v[0])+sum(abs(r[2][i][1]) for r in ranges)
                    for i,v in enumerate(indiv))
    errors = value(s["error"])+value(s["observation_error"])+value(s["margin"])
    residual = errors+g+(1+gain)*(drift+amp+diff*(magnitude+drift+amp))
    return dict(center=base[0].real, linear=linear, curvature=curvature,
                force_tail=tail, receiver=lam*residual)


def require_uniform_slit(study):
    """Fail closed on any slope or slope uncertainty in this proof path."""
    if any(value(study.get(key, 0)) != 0 for key in ("slit_slope", "slope_error", "slit_phase_rad", "phase_error_rad")):
        raise ValueError("expected uniform flat-phase slit weights")


def upper(*, study, counter, irradiance_W_m2, multiplier_N, bits=192, common_phase_deg=0,
          common_amplitude_error=0):
    """Conditional force upper bound for paired ±i measurements at 90°.

    Pass a slit_direction request decoded with parse_float=Decimal.
    Use one pointing link across all groups and one gain per group.
    Requires python-flint with global series cap >=3. Run single threaded.
    A negative upper bound is conditional on membership and compatibility.
    """
    if type(bits) is not int or not 96 <= bits <= 512 or ctx.cap < 3:
        raise ValueError("expected 96–512 bits and a series cap of at least three")
    with ctx.workprec(bits):
        s = study
        require_uniform_slit(s)
        supported = {"wavelength_nm", "radius_nm", "n", "max_order", "radius_error_nm",
                     "index_radius", "source", "slit_half_deg", "offset_limit_deg",
                     "gain_error", "margin", "error", "readings", "observation_error",
                     "differential_gain", "differential_offset_deg", "gain_links",
                     "offset_links", "correlated", "slit_slope", "slope_error", "shared_slope",
                     "slit_phase_rad"}
        if set(s)-supported:
            raise ValueError("unknown study fields in uniform-slit enclosure")
        rows = s["readings"]
        groups = {r["group"] for r in rows}
        links = s["offset_links"]
        if not (1 <= len(rows) <= 64 and isinstance(links, dict)
                and set(links) == groups and len(set(links.values())) == 1
                and all(isinstance(v, str) and v.strip() for v in links.values())
                and all(isinstance(g, str) and g.strip() for g in groups)
                and s.get("gain_links") is None):
            raise ValueError("use a shared pointing and free gain groups")
        for row in rows:
            if (set(row) != {"group", "angle_deg", "channel", "counter", "observed", "weight"}
                    or value(row["angle_deg"]) != 90 or row["channel"] not in ("S1", "S2")
                    or pair(row["counter"]) not in (acb(0, 1), acb(0, -1))):
                raise ValueError("expected 90-degree S1/S2 readings for ±i")
        widths = ("error", "margin", "gain_error", "observation_error", "index_radius",
                  "radius_error_nm", "differential_offset_deg", "differential_gain")
        n = pair(s["n"])
        if not (all(value(s[key]) >= 0 for key in widths)
                and value(s["radius_nm"]) > value(s["radius_error_nm"])
                and n.real > value(s["index_radius"]) and n.imag >= value(s["index_radius"])
                and value(s["wavelength_nm"]) > 0 and value(irradiance_W_m2) > 0
                and value(s["slit_half_deg"]) > 0 and value(s["offset_limit_deg"]) > 0
                and sum(value(s[key]) for key in ("slit_half_deg", "offset_limit_deg",
                                                   "differential_offset_deg")) <= 90
                and type(s["max_order"]) is int and 1 <= s["max_order"] <= 16
                and pair(counter) in (acb(0, 1), acb(0, -1))
                and 0 <= value(common_phase_deg) <= 90
                and 0 <= value(common_amplitude_error) < 1
                and value(multiplier_N) >= 0 and sum(abs(pair(r["weight"])) for r in rows) > 0):
            raise ValueError("invalid passive sphere, illumination, budgets or projection")
        q = dict(study=s, counter=counter, irradiance_W_m2=irradiance_W_m2,
                 common_phase_deg=common_phase_deg, common_amplitude_error=common_amplitude_error)
        parts = _budget(q, value(multiplier_N))
        bound = sum(parts.values())
        if not bound.is_finite():
            raise ArithmeticError("unresolved conditional force enclosure")
        return dict(upper_N=bound.upper(), terms_N=parts, negative=bool(bound < 0))


if __name__ == "__main__":
    import json
    import sys

    q = json.load(sys.stdin, parse_float=Decimal)
    result = upper(**q)
    print(json.dumps(dict(upper_N=str(result["upper_N"]), negative=result["negative"])))
