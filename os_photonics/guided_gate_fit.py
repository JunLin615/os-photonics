"""Sufficient compatible optical histories for finite uniform shutters."""
from fractions import Fraction
from .guided_gate_floor import _readings, pair_conflict


def _partition(rows, gain_slew):
    """Test a larger nominal gate against two adjacent nominal subgates."""
    intervals = [(x-w/2, x+w/2) for x, w, *_ in rows]
    lookup = {}
    for i, ab in enumerate(intervals):
        lookup.setdefault(ab, []).append(i)
    for i, (a, b) in enumerate(intervals):
        for j, (left, mid) in enumerate(intervals):
            if left != a or mid >= b:
                continue
            for k in lookup.get((mid, b), []):
                # Gains and offsets are common. Bound displacement from
                # nominal support using the individual timing allowances.
                def budget(m):
                    return rows[m][4]+gain_slew*rows[m][2]
                error = sum(rows[m][1]*budget(m) for m in (i, j, k))
                gap = rows[i][1]*rows[i][3]-sum(rows[m][1]*rows[m][3] for m in (j, k))
                if abs(gap) > error:
                    return [i, j, k]
    return None


def _grid(rows, end, split):
    edges = {Fraction(0), end}
    for x, w, *_ in rows:
        edges.update([x-w/2, x+w/2])
    edges = sorted(edges)
    return [a+(b-a)*i/split for a, b in zip(edges, edges[1:]) for i in range(split)]+edges[-1:]


def _verify(rows, times, power, g, offset, slew):
    if min(power) < 0:
        return False
    area = {times[0]: Fraction(0)}
    for i, (a, b) in enumerate(zip(times, times[1:])):
        if abs(power[i+1]-power[i]) > slew*(b-a):
            return False
        area[b] = area[a]+(power[i+1]+power[i])*(b-a)/2
    for x, w, _, y, e in rows:
        mean = (area[x+w/2]-area[x-w/2])/w
        if abs(g*mean+offset-y) > e:
            return False
    return True


def constant_fit(rows, gain, offset_W, end):
    """Exact constant witness on validated rational rows, or None."""
    g = Fraction(gain[1])
    offset = Fraction(offset_W[0])
    low = max(offset, max(y-e for _, _, _, y, e in rows))
    high = min(y+e for _, _, _, y, e in rows)
    if low > high:
        return None
    times = _grid(rows, end, 1)
    value = (low-offset)/g
    power = [value]*len(times)
    if not _verify(rows, times, power, g, offset, Fraction(0)):
        raise ArithmeticError("constant witness failed verification")
    return dict(status="witness", method="constant", gain=str(g), offset_W=str(offset),
                jitter_s=0, time_s=list(map(str, times)), power_W=list(map(str, power)))


def affine_fit(rows, gain, offset_W, slew, end):
    """Exact zero-jitter affine fit on the gate hull, constant outside it."""
    return _line(rows, gain, offset_W, slew, end, 0)


def shifted_fit(rows, gain, offset_W, slew, end):
    """Affine throughout the entire possible exposure hull, allowing independent shifts."""
    for sign in (1, -1):
        result = _line(rows, gain, offset_W, slew, end, sign)
        if result is not None:
            return result
    return None


def _line(rows, gain, offset_W, slew, end, sign):
    g, offset = Fraction(gain[1]), Fraction(offset_W[0])
    left = min(x-w/2-abs(sign)*j for x, w, j, *_ in rows)
    right = max(x+w/2+abs(sign)*j for x, w, j, *_ in rows)
    lower = [(x+sign*j, y-e) for x, _, j, y, e in rows]+[(left, offset), (right, offset)]
    upper = [(x-sign*j, y+e) for x, _, j, y, e in rows]
    lo = Fraction(0) if sign > 0 else -g*slew
    hi = Fraction(0) if sign < 0 else g*slew
    # Eliminate the common intercept. Each lower line must be
    # no higher than every upper line at the chosen slope.
    for x, a in lower:
        for z, b in upper:
            if z > x:
                hi = min(hi, (b-a)/(z-x))
            elif z < x:
                lo = max(lo, (b-a)/(z-x))
            elif a > b:
                return None
    if lo > hi:
        return None
    slope = min(hi, max(Fraction(0), lo))
    intercept = max(a-slope*x for x, a in lower)
    shifts = []
    adjusted = []
    for x, w, j, y, e in rows:
        shift = Fraction(0)
        if sign and slope:
            shift = min(j, max(-j, (y-intercept)/slope-x))
        shifts.append(shift)
        adjusted.append((x+shift, w, j, y, e))
    times = sorted(set(_grid(adjusted, end, 1)) | {left, right})
    power = [(intercept-offset+slope*max(left, min(t, right)))/g for t in times]
    if not _verify(adjusted, times, power, g, offset, slew):
        raise ArithmeticError("affine witness failed verification")
    return dict(status="witness", method="shifted_affine" if sign else "affine",
                gain=str(g), offset_W=str(offset), jitter_s=list(map(str, shifts)) if sign else 0,
                time_s=list(map(str, times)), power_W=list(map(str, power)),
                reading_slope_W_s=[str(lo), str(hi)])


def gate_fit(*, readings, gain, offset_W, slew_W_s, rounds, step_s, split, constant_fallback=False,
             affine_fallback=False):
    """Seek a witness, using zero jitter for the numerical search. An unsuccessful search leaves compatibility open."""
    rows = _readings(readings, gain, offset_W, slew_W_s, rounds, step_s)
    if type(split) is not int or split < 1:
        raise ValueError("use positive integer subdivisions")
    slew = Fraction(slew_W_s)
    conflict = _partition(rows, Fraction(gain[1])*slew)
    if conflict is None:
        conflict = pair_conflict(rows, Fraction(gain[1])*slew)
    if conflict is not None:
        return dict(status="inconsistent", conflict=conflict)
    try:
        import numpy as np
        from scipy.optimize import linprog
        from scipy.sparse import lil_matrix
    except ModuleNotFoundError as exc:
        if constant_fallback and exc.name in ("numpy", "scipy"):
            witness = constant_fit(rows, gain, offset_W, Fraction(step_s)*rounds)
            if witness is not None:
                return witness
        if affine_fallback and exc.name in ("numpy", "scipy"):
            witness = affine_fit(rows, gain, offset_W, slew, Fraction(step_s)*rounds)
            if witness is None:
                witness = shifted_fit(rows, gain, offset_W, slew, Fraction(step_s)*rounds)
            if witness is not None:
                return witness
        raise
    times = _grid(rows, Fraction(step_s)*rounds, split)
    index = {t: i for i, t in enumerate(times)}
    n = len(times)
    # Unknowns are gain times nodal power, gain, offset and common
    # absolute slack in gate and adjacent-power constraints.
    size = 2*(n-1+len(rows))
    matrix = lil_matrix((size, n+3))
    rhs = np.zeros(size)
    for i, (a, b) in enumerate(zip(times, times[1:])):
        for k, sign in enumerate((1, -1)):
            r = 2*i+k
            matrix[r, i], matrix[r, i+1] = sign, -sign
            matrix[r, n] = -float(slew*(b-a))
    for j, (x, w, _, y, e) in enumerate(rows):
        for k, sign in enumerate((1, -1)):
            r = 2*(n-1+j)+k
            for i in range(index[x-w/2], index[x+w/2]):
                weight = float(sign*(times[i+1]-times[i])/(2*w))
                matrix[r, i] += weight
                matrix[r, i+1] += weight
            matrix[r, n+1] = sign
            rhs[r] = float(sign*y+e)
    matrix[:, n+2] = 1.
    objective = np.zeros(n+3)
    objective[-1] = -1.
    result = linprog(objective, matrix.tocsr(), rhs, bounds=[(0., None)]*n+[gain, offset_W, (0., None)])
    if not result.success:
        return dict(status="unresolved", solver_status=int(result.status))
    g, offset = (Fraction(float(np.clip(result.x[n+i], *interval)))
                 for i, interval in enumerate((gain, offset_W)))
    power = [Fraction(float(q))/g for q in result.x[:n]]
    if not (gain[0] <= g <= gain[1] and offset_W[0] <= offset <= offset_W[1]
            and _verify(rows, times, power, g, offset, slew)):
        return dict(status="unresolved", solver_status=0)
    return dict(status="witness", gain=str(g), offset_W=str(offset), jitter_s=0,
                time_s=list(map(str, times)), power_W=list(map(str, power)))
