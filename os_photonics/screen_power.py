"""Combine mutually incoherent vector fields across detector planes."""
import json
import math
import sys

from . import session


def solve(*, source, dx_nm, dy_nm, steps, modes, n=1):
    """Specify incident watts per mode over one period, with a common screen train."""
    if not isinstance(source, str) or not source.strip() or not isinstance(modes, list) or not modes:
        raise ValueError("describe source and supply a nonempty mode list")
    if not isinstance(steps, list) or not any("detector" in step for step in steps):
        raise ValueError("at least one step needs a detector")
    records, planes = [], []
    names = set()
    shape = None
    with session() as run:
        for mode in modes:
            if set(mode) != {"id", "wavelength_nm", "power_W", "ex", "ey"}:
                raise ValueError("expected id, wavelength_nm, power_W, ex, ey")
            name, power = mode["id"], mode["power_W"]
            if not isinstance(name, str) or not name.strip() or name in names:
                raise ValueError("unique nonempty mode ids required")
            names.add(name)
            if type(power) not in (int, float) or not math.isfinite(power) or power <= 0:
                raise ValueError("positive incident watts required")
            wave = mode["wavelength_nm"]
            result = run(dict(task="screens", wavelength_nm=wave, n=n, steps=steps,
                              dx_nm=dx_nm, dy_nm=dy_nm, field_unit_v_m=1,
                              ex=mode["ex"], ey=mode["ey"]))["result"]
            grid = [len(result["ex"]), len(result["ex"][0])]
            if shape is not None and grid != shape:
                raise ValueError("modes must share the same window")
            shape = grid
            diagnostics = result["diagnostics"]
            base = diagnostics["incident"]["forward_W"]
            if base <= 0:
                raise ValueError("cannot normalize without positive forward power")
            ratio = power/base
            if not math.isfinite(ratio) or ratio <= 0:
                raise ValueError("unresolved power scale")
            records.append(dict(id=name, wavelength_nm=wave, power_W=power,
                                field_unit_v_m=math.sqrt(ratio), saved=result["saved"],
                                unit_diagnostics=diagnostics))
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
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
