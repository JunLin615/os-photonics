"""Incoherent calibrated vector paths to a shared, registered finite sensor."""
from math import fsum
import json
import sys

from . import solve as kernel
from .aperture_path import solve as propagate
from .screen_power import _response


def solve(*, source, modes, calibration, observations, response=None):
    """Use actual peak V/m per mode, with no inferred power normalization."""
    if not isinstance(modes, list) or not modes:
        raise ValueError("expected nonempty incoherent modes")
    gains = _response(calibration, response)
    records, missing, ids = [], [], set()
    geometry = None
    for mode in modes:
        if not isinstance(mode, dict) or set(mode) != {"id", "path"}:
            raise ValueError("supply mode id and aperture_path request")
        name = mode["id"]
        if not isinstance(name, str) or not name.strip() or name in ids:
            raise ValueError("expected distinct nonempty mode ids")
        ids.add(name)
        result = propagate(**mode["path"])
        last = result["steps"][-1]
        if "detector" not in last:
            raise ValueError("each path needs a final vector detector")
        d = last["detector"]
        registration = {key: d[key] for key in ("shape", "center_nm", "pitch_nm", "active_nm")}
        registration.update(frame=last["frame"])
        if geometry is not None and registration != geometry:
            raise ValueError("all final detector frames and pixels must coincide")
        geometry = registration
        wavelength = last["plane"]["wavelength_nm"]
        gain = gains.get(wavelength)
        if gain is None:
            missing.append(name)
        records.append(dict(id=name, wavelength_nm=wavelength, relative_DN_per_W=gain,
                            path=result))

    ny, nx = geometry["shape"]
    signed, equivalent, negative = [], [], []
    for j in range(ny):
        signed.append([])
        equivalent.append([])
        for i in range(nx):
            values = [r["path"]["steps"][-1]["detector"]["pixel_W"][j][i] for r in records]
            signed[j].append(fsum(values))
            back = [r["id"] for r, p in zip(records, values) if p < 0 and r["relative_DN_per_W"] != 0]
            if back:
                negative.append(dict(row=j, column=i, modes=back))
            equivalent[j].append(None if missing or back else
                                 fsum(r["relative_DN_per_W"]*p for r, p in zip(records, values)))
    status = "partial" if missing or negative else "covered"
    metric = {k+"_m": [x/1e9 for x in geometry[k+"_nm"]] for k in ("center", "pitch", "active")}
    prediction = dict(source=source, status=status, shape=[ny, nx], pixel_W=equivalent,
                      pixel_coverage=[[1]*nx for _ in range(ny)], **metric)
    check = kernel(dict(task="pixelcal", prediction=prediction, calibration=calibration,
                        observations=observations))["result"]
    result = dict(source=source, status=status, geometry=geometry, modes=records,
                  response=response, missing_modes=missing, backflow=negative,
                  signed_pixel_W=signed, signed_active_W=fsum(map(fsum, signed)),
                  equivalent_pixel_W=equivalent, comparison=check)
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
