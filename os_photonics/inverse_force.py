"""A shared-pointing constraint and inverse gain projection for quadrature data."""
from copy import deepcopy
from decimal import Decimal
from itertools import combinations

from flint import arb, acb, ctx

from .conditional_force import calc, pair, value, upper


def _dimensions(q):
    return [0, 1, 2, 3]+([4] if value(q["common_phase_deg"]) > 0 else [])+(
        [5] if value(q["common_amplitude_error"]) > 0 else [])+([6] if "_tilt" in q else [])


def _support(q, nominal, spans, amp):
    """Charge errors after dividing each group by its calibration gain."""
    s = q["study"]
    G = value(s["gain_error"])
    norm = sum(abs(pair(row["weight"])) for row in s["readings"])
    grouped = {}
    for row in s["readings"]:
        key = row["group"]
        v = pair(row["weight"])*pair(row["observed"])/norm
        grouped[key] = grouped.get(key, 0)+v
    costs = sum(value(s[key]) for key in ("error", "margin", "observation_error"))
    inverse = (costs+G*sum(abs(v) for v in grouped.values()))/(1-G)
    ratio = value(s["differential_offset_deg"])/value(s["offset_limit_deg"])
    drift = ratio*sum(abs(v[1]) for v in spans[3][2])
    cap = sum(abs(v[0])+sum(abs(r[2][i][1]) for r in spans.values())
              for i, v in enumerate(nominal))
    return inverse+drift+amp+value(s["differential_gain"])*(cap+drift+amp)


def _pointing(q):
    """Mirrored determinant contrast eliminates observed terms group by group."""
    q = dict(q, study=deepcopy(q["study"]))
    rows = q["study"]["readings"]
    for i, row in enumerate(rows):
        sign = -1 if i in (1, 2) else 1
        row["weight"] = [str(Decimal(str(v)).copy_negate()) if sign < 0 else v
                         for v in rows[i ^ 1]["observed"]]
    nominal = calc(q, arb(0), [], False)[2]
    spans = {i: calc(q, arb(0), [i], True) for i in _dimensions(q)}
    tolerance = _support(q, nominal, spans, spans[0][4])
    slopes = {i: sum(v[1] for v in r[2]) for i, r in spans.items()}
    lower = abs(slopes.pop(3)).lower()
    if not lower > 0:
        return arb(1)
    cost = tolerance+abs(sum(v[0] for v in nominal))+sum(abs(v) for v in slopes.values())
    return min(arb(1), (cost/lower).upper())


def _quadratic(q, lam, spans):
    """Absolute support of the second directional coefficient on a disk × box."""
    def mag(v):
        return abs(v).upper()

    diag = {i: mag(r[0][2].real) for i, r in spans.items()}
    cross = {}
    for i, j in combinations(spans, 2):
        plus = calc(q, lam, {i: 1, j: 1}, True)[0][2].real
        minus = calc(q, lam, {i: 1, j: -1}, True)[0][2].real
        cross[i, j] = mag((plus-minus)/2)
    # Index components 1 and 2 obey u²+v² ≤ 1, hence |uv| ≤ 1/2.
    cost = max(diag[1], diag[2])+cross.pop((1, 2))/2
    for i in diag.keys()-{1, 2}:
        a, b = (cross.pop(tuple(sorted((i, j)))) for j in (1, 2))
        cost += diag[i]+(a*a+b*b).sqrt()
    return cost+sum(cross.values())


def bound(**params):
    """Use ordered S1,S2 at +i then S1,S2 at −i in two independent gain groups.

    patch_level_N optionally refines the index disk for points reaching
    that level. upper_N always covers the full compatible family.
    """
    return _bound(tilted=False, **params)


def bound_linear(**params):
    """As bound, with shared linear amplitude and flat phase across the slit.

    effective_limit_deg constrains pointing plus the uncertain part of
    the real slope times the slit half width divided by three.
    """
    return _bound(tilted=True, **params)


def _bound(*, study, counter, irradiance_W_m2, multiplier_N, common_phase_deg=0,
           common_amplitude_error=0, patch_level_N=None, tilted):
    q = dict(study=deepcopy(study), counter=counter, irradiance_W_m2=irradiance_W_m2,
             common_phase_deg=common_phase_deg, common_amplitude_error=common_amplitude_error)
    if tilted:
        s = q["study"]
        with ctx.workprec(192):
            center = value(s.pop("slit_slope", 0))
            width = value(s.pop("slope_error", 0))
            if not (s.pop("shared_slope", True) is True and width >= 0
                    and abs(center)+width <= 1):
                raise ValueError("expected a shared nonnegative linear weight")
    baseline = upper(**q, multiplier_N=multiplier_N)
    rows = study["readings"]
    with ctx.workprec(192):
        if not (value(study["gain_error"]) < 1 and len(rows) == 4
                and len({r["group"] for r in rows}) == 2
                and all(r["group"] == rows[i ^ 1]["group"]
                        and r["channel"] == ("S1", "S2")[i % 2]
                        and pair(r["counter"]).imag == (1 if i < 2 else -1)
                        and abs(pair(r["observed"])) > 0 for i, r in enumerate(rows))):
            raise ValueError("expected two nonzero quadrature pairs and gain error below one")
        if tilted:
            if width > 0:
                effective = value(s["offset_limit_deg"])+width*value(s["slit_half_deg"])/3
                units = int((effective*10**9).upper().ceil().unique_fmpz())
                s["offset_limit_deg"] = str(units)+"e-9"
            if width > 0 or center != 0:
                q["_tilt"] = center, width
        initial = value(q["study"]["offset_limit_deg"])
        fraction = _pointing(q)
        width = initial*fraction
        # Round upward to the next multiple of 10^-9 degrees.
        units = max(1, int((width*10**9).upper().ceil().unique_fmpz()))
        if arb(units)/10**9 < initial:
            q["study"]["offset_limit_deg"] = str(units)+"e-9"
        lam = value(multiplier_N)
        dims = _dimensions(q)
        nominal = {i: calc(q, lam, [i], False) for i in dims}
        spans = {i: calc(q, lam, [i], True) for i in dims}
        base, _, individual, _, _ = nominal[0]
        _, _, _, tail, amp = spans[0]
        gradient = {i: r[0][1].real for i, r in nominal.items()}
        a, b = gradient.pop(1), gradient.pop(2)
        linear = (a*a+b*b).sqrt()+sum(abs(v) for v in gradient.values())
        curvature = _quadratic(q, lam, spans)
        receiver = lam*_support(q, individual, spans, amp)
        hi = (base[0].real+linear+curvature+tail+receiver).upper()
        if not hi.is_finite():
            raise ArithmeticError("unresolved inverse gain enclosure")
        result = dict(upper_N=hi, negative=bool(hi < 0), prior_projection_N=baseline["upper_N"],
                    pointing_limit_deg=q["study"]["offset_limit_deg"],
                    curvature_N=curvature, receiver_N=receiver)

        if tilted:
            del result["prior_projection_N"]
            result["effective_limit_deg"] = result.pop("pointing_limit_deg")

        if patch_level_N is not None:
            level = value(patch_level_N)
            length = (a*a+b*b).sqrt()
            # At F >= level the support loss in the normalized index u
            # cannot exceed hi-level. For the unit gradient direction d,
            # |u-d|² <= 2(1-u·d), giving a necessary patch radius.
            if length > 0 and hi > level:
                excess = (hi-level).upper()
                scale = (2*excess/length).sqrt().upper()
                if 0 < scale < 1:
                    shift = acb(a, b)/length
                    q["_index_patch"] = shift, scale
                    probes = {i: calc(q, lam, [i], False) for i in dims}
                    spans = {i: calc(q, lam, [i], True) for i in dims}
                    gradient = {i: r[0][1].real for i, r in probes.items()}
                    # Linear support over the original disk, translated to the patch.
                    g = acb(gradient.pop(1), gradient.pop(2))/scale
                    linear = abs(g)-(g*shift.conjugate()).real+sum(abs(v) for v in gradient.values())
                    curvature = _quadratic(q, lam, spans)
                    # The receiver and tail charges still cover the full disk.
                    local = (probes[0][0][0].real+linear+curvature+tail+receiver).upper()
                    if not local.is_finite():
                        raise ArithmeticError("unresolved index patch enclosure")
                    final = min(hi, max(level.upper(), local))
                    result.update(upper_N=final, negative=bool(final < 0), full_N=hi,
                                  patch_N=local, patch_scale=scale, patch_curvature_N=curvature)
        return result
