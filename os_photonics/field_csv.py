"""Resume forward propagation from an external plane of complex field samples."""
import csv
import hashlib
import io
import json
import math
import sys

from . import solve as kernel

_COLUMNS = "wavelength_nm,x_nm,y_nm,z_nm,component,real,imag,unit".split(",")


def solve(*, source, kind, phase, text, shape, dx_nm, dy_nm, steps, n=1, origin_nm=None):
    """Read a right-handed, x-fast periodic field with explicit phase convention."""
    if not isinstance(source, str) or not source.strip() or kind not in (
            "synthetic", "measured", "simulated", "fitted"):
        raise ValueError("describe source and kind")
    if phase not in ("exp(-iwt)", "exp(+iwt)"):
        raise ValueError("expected exp(-iwt) or exp(+iwt)")
    if not isinstance(shape, list) or len(shape) != 2 or any(
            type(v) is not int or not 1 <= v <= 128 for v in shape):
        raise ValueError("shape must be [rows, columns] within 1..128")
    if any(type(v) not in (int, float) or not math.isfinite(v) or v <= 0 for v in (dx_nm, dy_nm)):
        raise ValueError("positive finite grid pitches required")
    if origin_nm is None:
        origin_nm = [0, 0]
    if (not isinstance(origin_nm, list) or len(origin_nm) != 2
            or any(type(v) not in (int, float) or not math.isfinite(v) for v in origin_nm)):
        raise ValueError("expected first sample origin_nm [x,y]")
    rows, cols = shape
    data = csv.reader(io.StringIO(text, newline=""), strict=True)
    if next(data, None) != _COLUMNS:
        raise ValueError("unexpected CSV columns")
    fields = {}
    origin = None
    for line, row in enumerate(data, 2):
        if len(row) != len(_COLUMNS):
            raise ValueError(f"wrong column count on line {line}")
        wave, x, y, z, key, real, imag, unit = row
        wave, x, y, z, a, b = map(float, (wave, x, y, z, real, imag))
        if not all(map(math.isfinite, (wave, x, y, z, a, b))) or wave <= 0:
            raise ValueError(f"invalid number on line {line}")
        if origin is None:
            origin = wave, z, unit
        if origin != (wave, z, unit) or unit not in ("peak_V/m", "input_units"):
            raise ValueError("expected one wavelength, plane and common unit")
        if key not in ("field", "ex", "ey", "ez"):
            raise ValueError("unknown field component")
        x, y = x-origin_nm[0], y-origin_nm[1]
        ix, iy = round(x/dx_nm), round(y/dy_nm)
        if not (0 <= ix < cols and 0 <= iy < rows and
                abs(x/dx_nm-ix) <= 1e-9 and abs(y/dy_nm-iy) <= 1e-9):
            raise ValueError(f"off grid on line {line}")
        if key not in fields:
            fields[key] = [[None]*cols for _ in range(rows)]
        if fields[key][iy][ix] is not None:
            raise ValueError(f"duplicate sample on line {line}")
        fields[key][iy][ix] = [a, b if phase == "exp(-iwt)" else -b]
    if set(fields) not in ({"field"}, {"ex", "ey"}, {"ex", "ey", "ez"}) or any(
            None in row for g in fields.values() for row in g):
        raise ValueError("require complete scalar or vector grids")
    wave, z, unit = origin
    supplied = fields.pop("ez", None)
    if unit == "peak_V/m":
        if "ex" not in fields:
            raise ValueError("peak_V/m requires vector data")
        fields["field_unit_v_m"] = 1
    request = dict(task="screens", wavelength_nm=wave, dx_nm=dx_nm, dy_nm=dy_nm,
                   n=n, steps=steps, **fields)
    result = kernel(request)["result"]
    return dict(status="propagated", source=source, kind=kind, phase=phase, input_z_nm=z,
                origin_nm=origin_nm, output_z_nm=z+result["z_nm"], sha256=hashlib.sha256(text.encode()).hexdigest(),
                supplied_ez_ignored=supplied is not None, request=request, output=result)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
