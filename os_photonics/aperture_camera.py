"""Incoherent calibrated vector paths to a shared, registered finite sensor."""
from math import fsum
import json
import sys

from . import solve as kernel
from .camera_csv import attach
from .camera_shared import joint
from .aperture_path import solve as propagate
from .finite_aperture import _number
from .screen_power import _response


def assess(comparison, *, holdout_ids, max_chi2):
    """Check complete raw frames individually. Never pool shared calibration errors."""
    if (not isinstance(holdout_ids, list) or not holdout_ids
            or not all(isinstance(k, str) and k and k.strip() == k for k in holdout_ids)
            or len(set(holdout_ids)) != len(holdout_ids)
            or not _number(max_chi2) or max_chi2 < 0):
        raise ValueError("declare distinct holdout ids and a nonnegative per-frame chi2 limit")
    frames = {row["id"]: row for row in comparison["frames"]}
    predicted = any(p.get("predicted_saturated") for row in comparison["calibration"]["pixels"]
                    for p in row)
    decisions = []
    for name in holdout_ids:
        frame = frames.get(name)
        status, reason = "unresolved", None
        if frame is None:
            reason = "missing_frame"
        elif frame["split"] != "holdout":
            reason = "not_held_out"
        elif frame["excluded_count"] or frame["chi2"] is None:
            reason = "incomplete_frame"
        elif predicted:
            reason = "predicted_saturation"
        else:
            status = "pass" if frame["chi2"] <= max_chi2 else "fail"
        decisions.append(dict(id=name, status=status, reason=reason,
                              chi2=None if frame is None else frame["chi2"]))
    states = {r["status"] for r in decisions}
    status = "fail" if "fail" in states else "unresolved" if "unresolved" in states else "pass"
    return dict(status=status, holdout_ids=holdout_ids, max_chi2=max_chi2, frames=decisions)


def solve(*, source, modes, calibration, observations, response=None, criterion=None):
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
    result = dict(source=source, status=status, geometry=geometry, modes=records,
                  response=response, missing_modes=missing, backflow=negative,
                  signed_pixel_W=signed, signed_active_W=fsum(map(fsum, signed)),
                  equivalent_pixel_W=equivalent)
    return _compare(result, calibration, observations, criterion)


def _compare(result, calibration, observations, criterion):
    """Use the calibration-time material geometry to infer DN per watt."""
    geometry = result["geometry"]
    ny, nx = geometry["shape"]
    source, status = result["source"], result["status"]
    equivalent = result["equivalent_pixel_W"]
    metric = {k+"_m": [x/1e9 for x in geometry[k+"_nm"]] for k in ("center", "pitch", "active")}
    prediction = dict(source=source, status=status, shape=[ny, nx], pixel_W=equivalent,
                      pixel_coverage=[[1]*nx for _ in range(ny)], **metric)
    if observations is None:
        if criterion is not None:
            raise ValueError("acceptance requires observations")
        check, files = None, None
    else:
        calibration, observations, files = attach(calibration, observations, [ny, nx])
        check = kernel(dict(task="pixelcal", prediction=prediction, calibration=calibration,
                            observations=observations))["result"]
    result["comparison"] = check
    if files:
        result["csv_records"] = files
    if criterion is not None:
        limits = dict(criterion)
        combined = limits.pop("max_joint_chi2", None)
        decision = assess(check, **limits)
        if combined is not None:
            score = joint(check, calibration, observations, decision["frames"], combined)
            decision["joint"] = score
            if score["status"] == "fail":
                decision["status"] = "fail"
        result["acceptance"] = decision
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
