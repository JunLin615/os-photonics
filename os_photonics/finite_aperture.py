"""Scalar Rayleigh-Sommerfeld diffraction between finite registered planes."""
from cmath import exp
from math import hypot, isfinite, tau
import json
import sys


def _number(x):
    return type(x) in (int, float) and isfinite(x)


def _pair(p):
    return isinstance(p, list) and len(p) == 2 and all(map(_number, p))


def solve(*, source, plane, origin_nm, target_origin_nm, shape, dx_nm, dy_nm, gap_nm,
          subcells=1, input_z_nm=0):
    """Integrate constant source pixels into point samples in the forward half space."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the aperture and illumination")
    required = {"field", "dx_nm", "dy_nm", "wavelength_nm"}
    if not isinstance(plane, dict) or not required <= set(plane) <= required | {"n"}:
        raise ValueError("supply a scalar field, pitches, wavelength and optional real n")
    dx, dy = plane["dx_nm"], plane["dy_nm"]
    wave, n = plane["wavelength_nm"], plane.get("n", 1)
    if (not _pair(origin_nm) or not _pair(target_origin_nm) or not _number(input_z_nm)
            or not isinstance(shape, list) or len(shape) != 2
            or any(type(v) is not int or v < 1 for v in [*shape, subcells])
            or any(not _number(v) or v <= 0 for v in (dx, dy, dx_nm, dy_nm, wave, n, gap_nm))):
        raise ValueError("expected finite origins, positive pitches, gap, wavelength, n and grid counts")
    field = plane["field"]
    if (not isinstance(field, list) or not field
            or any(not isinstance(row, list) or not row or len(row) != len(field[0])
                   or not all(map(_pair, row)) for row in field)):
        raise ValueError("expected a rectangular array of complex pairs")
    k = tau*n/wave
    area = dx*dy/subcells**2
    emitters = []
    for j, row in enumerate(field):
        for i, pair in enumerate(row):
            amplitude = complex(*pair)
            if not amplitude:
                continue
            for b in range(subcells):
                for a in range(subcells):
                    u = origin_nm[0]+dx*(i+(a+.5)/subcells-.5)
                    v = origin_nm[1]+dy*(j+(b+.5)/subcells-.5)
                    emitters.append((u, v, amplitude*area))

    def sample(x, y):
        value = 0j
        for u, v, weight in emitters:
            r = hypot(x-u, y-v, gap_nm)
            value += weight*exp(1j*k*r)*(1-1j*k*r)*gap_nm/(tau*r**3)
        return [value.real, value.imag]

    grid = [[sample(target_origin_nm[0]+i*dx_nm, target_origin_nm[1]+j*dy_nm)
             for i in range(shape[1])] for j in range(shape[0])]
    result = dict(source=source, method="scalar_rayleigh_sommerfeld_I",
                  origin_nm=target_origin_nm, output_z_nm=input_z_nm+gap_nm,
                  plane=dict(field=grid, wavelength_nm=wave, n=n, dx_nm=dx_nm, dy_nm=dy_nm),
                  diagnostics=dict(nonzero_subcells=len(emitters), subcells=subcells,
                                   max_subcell_phase_span_rad=k*hypot(dx, dy)/subcells,
                                   subcell_diagonal_over_gap=hypot(dx, dy)/(subcells*gap_nm)))
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
