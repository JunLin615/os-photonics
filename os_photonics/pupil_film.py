"""Continuous film power envelopes over decentered rectangular pupil pixels."""
import json
import math
import sys
from . import solve
from .pupil_shift import _cells, _solve
from .sector_pupil import _number


def _angles(rect):
    a, b, c, d = rect
    # The closest point can lie on an edge or inside the tile.
    near = max(a, -b, 0)**2 + max(c, -d, 0)**2
    far = max(a*a, b*b) + max(c*c, d*d)
    def angle(r2, side):
        radius = math.nextafter(math.sqrt(math.nextafter(float(r2), side)), side)
        return math.degrees(math.asin(radius))
    lo = max(0., angle(near, 0.)-1e-10)
    hi = angle(far, 1.)+1e-10
    if hi >= 90:
        raise ValueError("require target tiles away from grazing")
    return lo, hi


def _envelopes(keys, stack, wavelength, count, **ranges):
    requests = []
    for pol, lo, hi in keys:
        edges = [lo]+[lo+(hi-lo)*i/count for i in range(1, count)]+[hi]
        for a, b in zip(edges, edges[1:]):
            requests.append(dict(task="anglebound", stack=stack, wavelength_nm=wavelength,
                                 range_deg=[a, b], polarization=pol, quantity="T",
                                 limit=1, max_depth=0, max_intervals=1, **ranges))
    values = []
    for start in range(0, len(requests), 256):
        for result in solve(requests[start:start+256]):
            # Use the entire enclosure even when the unit ceiling test
            # is unresolved. The peak and observed fields are samples.
            interval, = result["result"]["intervals"]
            values.append((max(0., interval["min"]-1e-9), min(1., interval["max"]+1e-9)))
    for i in range(0, len(values), count):
        group = values[i:i+count]
        yield min(lo for lo, _ in group), max(hi for _, hi in group)


def _prepare(stack, target, target_nm, tiles, angle_panels):
    if not isinstance(stack, dict) or _number(stack.get("incident_n", 1)) != 1:
        raise ValueError("require a film stack in air")
    if (not isinstance(tiles, (list, tuple)) or len(tiles) != 2 or
            any(type(n) is not int or n < 1 for n in (*tiles, angle_panels))):
        raise ValueError("specify positive tile counts and angular subdivision count")
    nx, ny = tiles
    cells, weights, keys, rows = [], [], [], []
    for index, (a, b, c, d) in enumerate(_cells(target)):
        row = target[index]
        if "T" in row or row.get("polarization") not in ("s", "p"):
            raise ValueError("specify local s or p instead of fixed transmission")
        dx, dy = (b-a)/nx, (d-c)/ny
        power = _number(row["incident_W"])/(nx*ny)
        for j in range(ny):
            for i in range(nx):
                rect = a+i*dx, a+(i+1)*dx, c+j*dy, c+(j+1)*dy
                lo, hi = _angles(rect)
                cells.append(rect)
                weights.append(power)
                keys.append((row["polarization"], lo, hi))
                rows.append(dict(target_index=index, angle_deg=[lo, hi]))
    unique = dict.fromkeys(keys)
    table = dict(zip(unique, _envelopes(unique, stack, target_nm, angle_panels)))
    for row, key in zip(rows, keys):
        row["T"] = table[key]
    pair = [[_number(table[key][k]) for key in keys] for k in range(2)]
    return cells, weights, pair, rows


def bounds(*, source, target_nm, pilot_nm, stack, target, pilot, shift_u, shift_v,
           chromatic_error, panels=4, tiles=(1, 1), angle_panels=16, followup=None, combine_edges=False):
    """Bound the power ratio across angle, within-pixel shading and shared shift."""
    prepared = _prepare(stack, target, target_nm, tiles, angle_panels)
    return _evaluate(prepared, source=source, target_nm=target_nm, pilot_nm=pilot_nm, pilot=pilot,
                     shift_u=shift_u, shift_v=shift_v, chromatic_error=chromatic_error,
                     panels=panels, tiles=tiles, angle_panels=angle_panels, followup=followup,
                     combine_edges=combine_edges)


def _evaluate(prepared, *, source, target_nm, pilot_nm, pilot, shift_u, shift_v,
              chromatic_error, panels, tiles, angle_panels, followup, combine_edges):
    cells, weights, pair, rows = prepared
    total = None
    if followup is not None:
        if len(_cells(pilot)) != 1 or followup.get("axis") not in ("u", "v"):
            raise ValueError("one full monitor and one u or v cut required")
        total = pilot[0]
        axis, edge = followup["axis"], followup["edge"]
        a, b = total[axis]
        if not _number(a) < _number(edge) < _number(b):
            raise ValueError("cut must be strictly inside the monitor")
        first = {k: followup[k] for k in ("reading", "offset", "gain")}
        rest = dict(reading=[0, 1], offset=[0, 0], gain=[1, 1])
        for k in ("u", "v"):
            first[k] = [edge, b] if k == axis else total[k]
            rest[k] = [a, edge] if k == axis else total[k]
        pilot = [first, rest]
    low, high = [
        _solve(targets=cells, watts=weights, trans=t, source=source,
               target_nm=target_nm, pilot_nm=pilot_nm, pilot=pilot,
               shift_u=shift_u, shift_v=shift_v, chromatic_error=chromatic_error,
               panels=panels, response_bounds=pair, total=total, combine_edges=combine_edges)
        for t in pair]
    report = dict(low, tiles=tiles, angle_panels=angle_panels, rows=rows)
    if total is not None:
        report["followup"] = followup
    if low["status"] == "bounded":
        # Minimize the upper surrogate and maximize the lower to find
        # masks with one-sided guarantees for the actual film.
        report.update(low=high["low"], high=low["high"],
                      fraction=[low["fraction"][0], high["fraction"][1]])
    return report


def select(*, candidates, source, target_nm, pilot_nm, stack, target, pilot, shift_u, shift_v,
           chromatic_error, panels=4, tiles=(1, 1), angle_panels=16, combine_edges=False):
    """Rank predicted extra readings by the smallest outer upper bound."""
    if not isinstance(candidates, list) or not candidates or not all(isinstance(c, dict) for c in candidates):
        raise ValueError("supply candidate cuts with predicted reading intervals")
    prepared = _prepare(stack, target, target_nm, tiles, angle_panels)
    reports = [_evaluate(prepared, source=source, target_nm=target_nm, pilot_nm=pilot_nm,
                         pilot=pilot, shift_u=shift_u, shift_v=shift_v, chromatic_error=chromatic_error,
                         panels=panels, tiles=tiles, angle_panels=angle_panels, followup=row,
                         combine_edges=combine_edges)
               for row in candidates]
    eligible = [i for i, r in enumerate(reports)
                if r["status"] == "bounded" and not r["dark_not_excluded"]]
    best = min(eligible, key=lambda i: reports[i]["fraction"][1], default=None)
    return dict(selected=best, reports=reports)


if __name__ == "__main__":
    print(json.dumps(bounds(**json.load(sys.stdin)), allow_nan=False))
