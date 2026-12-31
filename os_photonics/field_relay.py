"""Registered ideal imaging and periodic continuation of forward complex fields."""
from cmath import exp
from math import isfinite, tau, sqrt, hypot
import json
import sys

from . import solve as kernel


def _finite(x):
    return type(x) in (int, float) and isfinite(x)


def _orders(n):
    return [j if 2*j < n else j-n for j in range(n)]


def _plan(positions, orders, factor):
    return [[factor*exp(1j*tau*p*k) for k in orders] for p in positions]


def _transform(values, x, y, analysis=False):
    def axis(rows, plan):
        # A uniform input has exactly zero non-DC orders. Avoid spurious
        # evanescent residue in the dark port of a balanced coupler.
        return [[row[0]]+[0j]*(len(plan)-1) if analysis and all(z == row[0] for z in row)
                else [sum(a*b for a, b in zip(row, coeffs)) for coeffs in plan] for row in rows]
    return list(zip(*axis(zip(*axis(values, x)), y)))


def _axis(n, pitch, origin, count, spacing, offset, m):
    period = pitch*n
    orders = _orders(n)
    analysis = _plan(
        [-k/n for k in orders], range(n), 1/n)
    synthesis = _plan([((offset+i*spacing)/m-origin)/period for i in range(count)], orders, 1)
    lo, hi = sorted([m*(origin-pitch/2), m*(origin+period-pitch/2)])
    start = offset-spacing/2
    overlap = max(0, min(hi, start+count*spacing)-max(lo, start))
    return analysis, synthesis, [k/period for k in orders], min(1, overlap/(count*spacing))


def solve(*, plane, origin_nm, shape, dx_nm, dy_nm, target_origin_nm, steps,
          magnification=1, phase_rad=0, periodic_extension=False, image_z_nm=0):
    """Image one periodic screens input plane, then propagate on a new parallel grid."""
    m = magnification
    if (not all(isinstance(p, list) and len(p) == 2 and all(map(_finite, p))
                for p in (origin_nm, target_origin_nm))
            or not isinstance(shape, list) or len(shape) != 2
            or any(type(v) is not int or not 1 <= v <= 128 for v in shape)
            or not all(map(_finite, (m, dx_nm, dy_nm, phase_rad, image_z_nm)))
            or not m or min(dx_nm, dy_nm) <= 0 or type(periodic_extension) is not bool):
        raise ValueError("invalid origins, sampling, magnification or phase")
    if "steps" in plane or "task" in plane:
        raise ValueError("plane takes screens input without steps or task")
    incident = kernel(dict(plane, task="screens", steps=[dict(gap_nm=0)]))["result"]
    before = incident["diagnostics"]["incident"]
    keys = ["field"] if "field" in plane else ["ex", "ey"]
    h, w = len(plane[keys[0]]), len(plane[keys[0]][0])
    ax, sx, fx, cx = _axis(w, plane["dx_nm"], origin_nm[0], shape[1], dx_nm, target_origin_nm[0], m)
    ay, sy, fy, cy = _axis(h, plane["dy_nm"], origin_nm[1], shape[0], dy_nm, target_origin_nm[1], m)
    result = dict(input=before, coverage=cx*cy, target_origin_nm=target_origin_nm,
                  origin_nm=origin_nm, magnification=m, phase_rad=phase_rad,
                  image_z_nm=image_z_nm, periodic_extension=periodic_extension, request=None, output=None)
    if cx*cy < 1-1e-12 and not periodic_extension:
        return dict(result, status="incomplete_window")

    lam = plane["wavelength_nm"]/before.get("host", {}).get("phase_index", plane.get("n", 1))
    spectra = [_transform([[complex(*v) for v in row] for row in plane[key]], ax, ay, analysis=True)
               for key in keys]
    mapped = [[[0j]*w for _ in range(h)] for key in keys]
    rejected = dict(outside_target_band=0., nonpropagating=0.)
    scale = exp(1j*phase_rad)/abs(m)
    for y, v in enumerate(fy):
        for x, u in enumerate(fx):
            values = [g[y][x] for g in spectra]
            energy = sum(abs(a)**2 for a in values)
            if not (-.5 <= u*dx_nm/m < .5 and -.5 <= v*dy_nm/m < .5):
                rejected["outside_target_band"] += energy
                continue
            if abs(m) != 1:
                rho = hypot(u, v)
                q = 1-(lam*rho)**2
                r = 1-(lam*rho/m)**2
                if min(q, r) <= 1e-14:
                    rejected["nonpropagating"] += energy
                    continue
                # Preserve normal flux per order over the magnified period.
                gain = (q/r)**.25
                if len(keys) == 2 and rho:
                    a, b = u/rho, v/rho
                    ex, ey = values
                    p = (a*ex+b*ey)/gain
                    s = (a*ey-b*ex)*gain
                    values = [a*p-b*s, b*p+a*s]
                else:
                    values = [z*gain for z in values]
            for g, z in zip(mapped, values):
                g[y][x] = scale*z

    request = dict(plane, task="screens", steps=steps, dx_nm=dx_nm, dy_nm=dy_nm)
    for key, g in zip(keys, mapped):
        request[key] = [[[z.real, z.imag] for z in row] for row in _transform(g, sx, sy)]
    output = kernel(request)["result"]
    return dict(result, status="propagated", rejected_transverse_mean_square=rejected,
                output_z_nm=image_z_nm+output["z_nm"], request=request, output=output)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
