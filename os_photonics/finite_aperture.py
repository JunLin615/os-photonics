"""Scalar and vector half-space diffraction between finite registered planes."""
from cmath import exp
from math import fsum, hypot, isfinite, tau
import json
import sys


def _number(x):
    return type(x) in (int, float) and isfinite(x)


def _pair(p):
    return isinstance(p, list) and len(p) == 2 and all(map(_number, p))


def _vector(emitters, x, y, z, k, n):
    # G=e^(ikr)/(2 pi r), grad G = d R, Hess G = d I + h RR^T.
    ex = ey = ez = hx = hy = hz = 0j
    for u, v, ax, ay in emitters:
        a, b = x-u, y-v
        r = hypot(a, b, z)
        g = exp(1j*k*r)/(tau*r)
        d = g*(1j*k*r-1)/r**2
        h = g*(3-3j*k*r-(k*r)**2)/r**4
        ex -= z*d*ax
        ey -= z*d*ay
        ez += d*(a*ax+b*ay)
        cross = h*(b*ax-a*ay)
        hx += a*cross-(k*k*g+d)*ay
        hy += b*cross+(k*k*g+d)*ax
        hz += z*cross
    scale = n/(1j*k*376.730313)
    return ex, ey, ez, hx*scale, hy*scale, hz*scale


def _flux(ex, ey, ez, hx, hy, hz):
    return .5*(ex*hy.conjugate()-ey*hx.conjugate()).real


def _detector_grid(spec):
    required = {"shape", "center_nm", "pitch_nm", "samples_per_axis"}
    if not isinstance(spec, dict) or not required <= set(spec) <= required | {"active_nm", "save_subpixels"}:
        raise ValueError("expected detector shape, center, pitch, samples and optional active area")
    shape, center, pitch = spec["shape"], spec["center_nm"], spec["pitch_nm"]
    active, count = spec.get("active_nm", pitch), spec["samples_per_axis"]
    if (not _pair(shape) or any(type(v) is not int or v < 1 for v in [*shape, count])
            or not all(map(_pair, (center, pitch, active)))
            or any(not 0 < a <= p for a, p in zip(active, pitch))):
        raise ValueError("invalid detector grid, active rectangle or quadrature count")
    if type(spec.get("save_subpixels",False)) is not bool:
        raise ValueError("save_subpixels must be boolean")
    return shape,center,pitch,active,count


def _detector(spec, sample, check=None, flux_density=_flux):
    shape,center,pitch,active,count = _detector_grid(spec)
    rows, cols = shape
    if check is not None:
        for sign in (-1, 1):
            for other in (-1, 1):
                check(center[0]+sign*((cols-1)*pitch[0]+active[0])/2,
                      center[1]+other*((rows-1)*pitch[1]+active[1])/2)

    save = spec.get("save_subpixels", False)
    extra = {}
    if save:
        extra["subpixel_W"] = [[None]*cols for _ in range(rows)]

    def integrate(i, j, m):
        x = center[0]+(i-(cols-1)/2)*pitch[0]
        y = center[1]+(j-(rows-1)/2)*pitch[1]
        def density(a, b):
            return flux_density(*sample(x+((a+.5)/m-.5)*active[0], y+((b+.5)/m-.5)*active[1]))

        values = (density(a, b) for a in range(m) for b in range(m))
        if save and m == 2*count:
            values = list(values)
            area = active[0]*active[1]*1e-18/m**2
            extra["subpixel_W"][j][i] = [[values[a*m+b]*area for a in range(m)] for b in range(m)]
        return fsum(values)*active[0]*active[1]*1e-18/m**2

    def pixels(m):
        return [[integrate(i, j, m) for i in range(cols)] for j in range(rows)]

    coarse = pixels(count)
    fine = pixels(2*count)
    delta = [[f-c for f, c in zip(fr, cr)] for fr, cr in zip(fine, coarse)]
    return dict(shape=shape, center_nm=center, pitch_nm=pitch, active_nm=active,
                fine_samples_per_axis=2*count, pixel_W=fine, pixel_change_W=delta,
                active_W=fsum(map(fsum, fine)), active_change_W=fsum(map(fsum, delta)), **extra)


def _sources(plane,subcells,origin_nm,first=(0,0)):
    vector = "ex" in plane
    field = plane["ex" if vector else "field"]
    dx,dy = plane["dx_nm"],plane["dy_nm"]
    if vector:
        unit,other = plane["field_unit_v_m"],plane["ey"]
    active = plane.get("active_nm")
    wx,wy = (dx,dy) if active is None else active
    area = wx*wy/subcells**2
    carrier = plane.get("carrier_uv")
    if "carrier_uv" in plane:
        if not _pair(carrier) or hypot(*carrier)>=1:
            raise ValueError("require propagating transverse direction cosines")
        k = tau*plane.get("n",1)/plane["wavelength_nm"]

    for j, row in enumerate(field):
        for i, pair in enumerate(row):
            weights = (complex(*pair)*area,)
            if vector:
                weights = (weights[0]*unit, complex(*other[j][i])*area*unit)
            if not any(weights):
                continue
            for b in range(subcells):
                for a in range(subcells):
                    u = origin_nm[0]+dx*(first[1]+i+(a+.5)/subcells-.5)
                    v = origin_nm[1]+dy*(first[0]+j+(b+.5)/subcells-.5)
                    if active is not None:
                        u = origin_nm[0]+dx*(first[1]+i)+wx*((a+.5)/subcells-.5)
                        v = origin_nm[1]+dy*(first[0]+j)+wy*((b+.5)/subcells-.5)
                    if carrier is None:
                        yield u, v, *weights
                    else:
                        du,dv = wx*((a+.5)/subcells-.5),wy*((b+.5)/subcells-.5)
                        phase = exp(1j*k*(carrier[0]*du+carrier[1]*dv))
                        yield u, v, *(z*phase for z in weights)

def _integrate(*, source, plane, origin_nm, target_origin_nm, shape, dx_nm, dy_nm, gap_nm,
               subcells, input_z_nm, detector, frame=None, capture=None, first=(0,0), emitters=None, visibility=None):
    """Integrate constant source pixels into point samples in the forward half space."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the aperture and illumination")
    vector = isinstance(plane, dict) and "ex" in plane
    if detector is not None and not vector:
        raise ValueError("detector needs calibrated vector fields")
    required = {"dx_nm", "dy_nm", "wavelength_nm"}
    required.update(("ex", "ey", "field_unit_v_m") if vector else ("field",))
    if not isinstance(plane, dict) or not required <= set(plane) <= required | {"n","active_nm","carrier_uv"}:
        raise ValueError("supply scalar or calibrated tangential fields, pitches, wavelength and optional real n")
    dx, dy = plane["dx_nm"], plane["dy_nm"]
    wave, n = plane["wavelength_nm"], plane.get("n", 1)
    if (not _pair(origin_nm) or not _pair(target_origin_nm) or not _number(input_z_nm)
            or not isinstance(shape, list) or len(shape) != 2
            or any(type(v) is not int or v < 1 for v in [*shape, subcells])
            or any(not _number(v) or v <= 0 for v in (dx, dy, dx_nm, dy_nm, wave, n, gap_nm))):
        raise ValueError("expected finite origins, positive pitches, gap, wavelength, n and grid counts")
    if "active_nm" in plane and (not _pair(plane["active_nm"]) or
            any(not 0<a<=b for a,b in zip(plane["active_nm"],(dx,dy)))):
        raise ValueError("active emitter rectangles must fit their pitches")
    field = plane["ex" if vector else "field"]
    if (not isinstance(field, list) or not field
            or any(not isinstance(row, list) or not row or len(row) != len(field[0])
                   or not all(map(_pair, row)) for row in field)):
        raise ValueError("expected a rectangular array of complex pairs")
    if vector:
        unit, other = plane["field_unit_v_m"], plane["ey"]
        if (not _number(unit) or unit <= 0 or not isinstance(other, list) or len(other) != len(field)
                or any(not isinstance(row, list) or len(row) != len(field[0])
                       or not all(map(_pair, row)) for row in other)):
            raise ValueError("expected matching ey and a positive peak V/m scale")
    k = tau*n/wave
    if emitters is None:
        emitters = list(_sources(plane,subcells,origin_nm))

    minimum = gap_nm

    def position(u, v, w=0):
        nonlocal minimum
        anchor, axes = frame
        x, y, z = [a+u*b+v*c+w*d for a, b, c, d in zip(anchor, *axes)]
        if z <= 0:
            raise ValueError("observation must lie in the forward half space")
        minimum = min(minimum, z)
        return x, y, z

    def sample(x, y, normal_offset=0, *, visible=visibility):
        z = gap_nm
        if frame is not None:
            x, y, z = position(x, y, normal_offset)
        if vector:
            selected = emitters
            if visible is not None:
                selected = (e for e in emitters if visible(e[0],e[1],(x,y,z)))
            fields = _vector(selected, x, y, z, k, n)
            if frame is None:
                return fields
            return tuple(sum(a*b for a, b in zip(axis, values))
                         for values in (fields[:3], fields[3:]) for axis in frame[1])
        value = 0j
        for u, v, weight in emitters:
            r = hypot(x-u, y-v, z)
            value += weight*exp(1j*k*r)*(1-1j*k*r)*z/(tau*r**3)
        return [value.real, value.imag]

    grid = [[sample(target_origin_nm[0]+(i+first[1])*dx_nm, target_origin_nm[1]+(j+first[0])*dy_nm)
             for i in range(shape[1])] for j in range(shape[0])]
    result = dict(source=source, status="propagated", method="scalar_rayleigh_sommerfeld_I",
                  origin_nm=target_origin_nm, output_z_nm=input_z_nm+gap_nm,
                  plane=dict(field=grid, wavelength_nm=wave, n=n, dx_nm=dx_nm, dy_nm=dy_nm),
                  diagnostics=dict(nonzero_subcells=len(emitters), subcells=subcells,
                                   max_subcell_phase_span_rad=k*hypot(dx, dy)/subcells,
                                   subcell_diagonal_over_gap=hypot(dx, dy)/(subcells*gap_nm)))
    if vector:
        def component(i):
            return [[[s[i].real, s[i].imag] for s in row] for row in grid]

        result["plane"].pop("field")
        result["plane"].update(ex=component(0), ey=component(1), field_unit_v_m=1)
        result.update(method="vector_half_space", ez_V_m=component(2),
                      H_A_m={axis: component(i+3) for i, axis in enumerate("xyz")},
                      flux_z_W_m2=[[_flux(*s) for s in row] for row in grid])
        if detector is not None:
            result["detector"] = _detector(detector, sample, position if frame else None)
    if frame is not None:
        result.pop("output_z_nm")
        result.pop("origin_nm")
        result["diagnostics"].update(min_normal_gap_nm=minimum,
                                     subcell_diagonal_over_gap=hypot(dx, dy)/(subcells*minimum))
    if capture is not None:
        capture(sample)
    json.dumps(result, allow_nan=False)
    return result


def solve(*, source, plane, origin_nm, target_origin_nm, shape, dx_nm, dy_nm, gap_nm,
          subcells=1, input_z_nm=0, detector=None):
    """Integrate constant source pixels onto a parallel grid."""
    return _integrate(source=source, plane=plane, origin_nm=origin_nm, target_origin_nm=target_origin_nm,
                      shape=shape, dx_nm=dx_nm, dy_nm=dy_nm, gap_nm=gap_nm, subcells=subcells,
                      input_z_nm=input_z_nm, detector=detector)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
