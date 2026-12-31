"""Combine mutually incoherent vector fields across detector planes."""
import json
import math
import sys

from . import session
from .field_relay import solve as relay


def solve(*, source, dx_nm, dy_nm, steps, modes, n=1, cameras=None, target=None):
    """Specify incident watts per mode over one period, with a common screen train."""
    if not isinstance(source, str) or not source.strip() or not isinstance(modes, list) or not modes:
        raise ValueError("describe source and supply a nonempty mode list")
    if not isinstance(steps, list) or not any("detector" in step for step in steps):
        raise ValueError("at least one step needs a detector")
    if target is not None and (not isinstance(target, dict) or
            set(target) != {"shape", "origin_nm"}):
        raise ValueError("expected common target shape and origin_nm")
    records, planes = [], []
    names = set()
    shape = None
    with session() as run:
        for mode in modes:
            required = {"id", "wavelength_nm", "power_W", "ex", "ey"}
            if target is not None:
                required.add("object")
            if set(mode) != required:
                raise ValueError(f"expected mode keys {sorted(required)}")
            name, power = mode["id"], mode["power_W"]
            if not isinstance(name, str) or not name.strip() or name in names:
                raise ValueError("unique nonempty mode ids required")
            names.add(name)
            if type(power) not in (int, float) or not math.isfinite(power) or power <= 0:
                raise ValueError("positive incident watts required")
            wave = mode["wavelength_nm"]
            fields = dict(wavelength_nm=wave, n=n, field_unit_v_m=1,
                          ex=mode["ex"], ey=mode["ey"])
            extra = {}
            if target is None:
                result = run(dict(task="screens", steps=steps, dx_nm=dx_nm, dy_nm=dy_nm,
                                  **fields))["result"]
                base = result["diagnostics"]["incident"]["forward_W"]
            else:
                obj = mode["object"]
                grid_keys = {"dx_nm", "dy_nm", "origin_nm"}
                if (not isinstance(obj, dict) or not grid_keys <= set(obj)
                        or set(obj)-grid_keys-{"magnification", "phase_rad", "periodic_extension"}):
                    raise ValueError("expected object grid and optional relay parameters")
                transfer = relay(plane=dict(fields, dx_nm=obj["dx_nm"], dy_nm=obj["dy_nm"]),
                                 origin_nm=obj["origin_nm"], shape=target["shape"],
                                 target_origin_nm=target["origin_nm"], dx_nm=dx_nm, dy_nm=dy_nm,
                                 steps=steps, **{k: v for k, v in obj.items() if k not in grid_keys})
                if transfer["output"] is None:
                    raise ValueError(f"{name}: incomplete image coverage {transfer['coverage']}")
                result = transfer.pop("output")
                transfer.pop("request")
                extra["relay"] = transfer
                base = transfer["input"]["forward_W"]
            grid = [len(result["ex"]), len(result["ex"][0])]
            if shape is not None and grid != shape:
                raise ValueError("modes must share the same window")
            shape = grid
            diagnostics = result["diagnostics"]
            if base <= 0:
                raise ValueError("cannot normalize without positive forward power")
            ratio = power/base
            if not math.isfinite(ratio) or ratio <= 0:
                raise ValueError("unresolved power scale")
            records.append(dict(id=name, wavelength_nm=wave, power_W=power,
                                field_unit_v_m=math.sqrt(ratio), saved=result["saved"],
                                unit_diagnostics=diagnostics, **extra))
            for i, exit_plane in enumerate(diagnostics["planes"]):
                d = exit_plane.get("detector")
                if i == len(planes):
                    plane = dict(step=i, z_nm=exit_plane["z_nm"], forward_W=0.)
                    if d:
                        plane.update(status=d["status"], pixel_coverage=d["pixel_coverage"],
                                     pixel_covered_W=[[0.]*d["shape"][1] for _ in d["pixel_W"]])
                    planes.append(plane)
                plane = planes[i]
                plane["forward_W"] += ratio*exit_plane["forward_W"]
                if d:
                    for row, pixels in zip(plane["pixel_covered_W"], d["pixel_covered_flux_W"]):
                        for x, (real, _) in enumerate(pixels):
                            row[x] += ratio*real
                    plane["pixel_W"] = [[v if p is not None else None for v, p in zip(row, mask)]
                                        for row, mask in zip(plane["pixel_covered_W"], d["pixel_W"])]
                    plane["covered_W"] = math.fsum(map(math.fsum, plane["pixel_covered_W"]))
                    plane["active_W"] = plane["covered_W"] if d["status"] == "covered" else None
    status = "partial" if any(p.get("status") == "partial" for p in planes) else "covered"
    result = dict(source=source, status=status, shape=shape, planes=planes, modes=records,
                  incident_W=math.fsum(m["power_W"] for m in records))
    if target is not None:
        result["target"] = target
        result["image_W"] = math.fsum(m["field_unit_v_m"]**2 *
                                      m["unit_diagnostics"]["incident"]["forward_W"] for m in records)
    if cameras is not None:
        if not isinstance(cameras, list) or not cameras:
            raise ValueError("expected a nonempty list of camera checks")
        result["cameras"] = [compare(result, **camera) for camera in cameras]
        if any(c["missing_modes"] for c in result["cameras"]):
            result["status"] = "partial"
    json.dumps(result, allow_nan=False)
    return result


def compare(result, *, step, calibration, observations, response=None):
    """Apply an independently supplied relative DN/W curve at one detector."""
    from . import solve as kernel

    if type(step) is not int or not 0 <= step < len(result["planes"]):
        raise ValueError("invalid step")
    if "pixel_W" not in result["planes"][step]:
        raise ValueError("step needs a detector")
    gain = _response(calibration, response)
    plane = result["planes"][step]
    missing, factors = [], []
    for mode in result["modes"]:
        d = mode["unit_diagnostics"]["planes"][step]["detector"]
        factor = gain.get(mode["wavelength_nm"])
        if factor is None:
            missing.append(mode["id"])
        else:
            factors.append((factor * mode["field_unit_v_m"]**2, d["pixel_W"]))

    def expected(y, x):
        if missing or plane["pixel_W"][y][x] is None:
            return None
        if any(weight and values[y][x] < 0 for weight, values in factors):
            raise ValueError("signed backflow cannot be used as camera power")
        return math.fsum(weight*values[y][x] for weight, values in factors)

    ny, nx = d["shape"]
    pixels = [[expected(y, x) for x in range(nx)] for y in range(ny)]
    geometry = {key+"_m": [v/1e9 for v in d[key+"_nm"]] for key in ("center", "pitch", "active")}
    prediction = dict(source=result["source"], shape=d["shape"], **geometry,
                      status="missing_response" if missing else plane["status"],
                      pixel_W=pixels, pixel_coverage=plane["pixel_coverage"])
    comparison = kernel(dict(task="pixelcal", prediction=prediction,
                             calibration=calibration, observations=observations))["result"]
    return dict(step=step, z_nm=plane["z_nm"], missing_modes=missing, response=response,
                equivalent_pixel_W=pixels, comparison=comparison)


def _response(calibration, response):
    reference = calibration["wavelength_nm"]
    gain = {reference: 1.}
    if response is not None:
        if (not isinstance(response.get("source"), str) or not response["source"].strip()
                or response.get("kind") not in ("synthetic", "measured", "fitted")
                or response.get("instrument") != calibration["instrument"]):
            raise ValueError("supply matching response provenance")
        for wavelength, factor in response["relative_DN_per_W"]:
            if (any(type(v) not in (int, float) or not math.isfinite(v) for v in (wavelength, factor))
                    or wavelength <= 0 or factor < 0 or wavelength in gain):
                raise ValueError("expected distinct non-reference wavelengths and nonnegative gains")
            gain[wavelength] = factor
    return gain


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
