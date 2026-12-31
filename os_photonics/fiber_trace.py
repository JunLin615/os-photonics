"""Drive a matched fiber from weighted tangential traces at both ends."""
import json
from math import isfinite
import sys

from . import finite_aperture, path_ports, port_receiver, solve as kernel


def _aperture(trace, wavelength, start_nm):
    if set(trace) != {"aperture", "axis_nm"}:
        raise ValueError("supply aperture and fiber axis_nm")
    axis = trace["axis_nm"]
    if (not isinstance(axis, list) or len(axis) != 2 or
            any(type(x) not in (float, int) or not isfinite(x) for x in axis)):
        raise ValueError("axis_nm must give finite x,y coordinates")
    job = trace["aperture"]
    plane = job["plane"]
    if "ex" not in plane or "wavelength_nm" in plane:
        raise ValueError("supply a vector aperture plane without wavelength, set by frequency_Hz")
    if job["shape"][0]*job["shape"][1] > 16384:
        raise ValueError("fiberport accepts up to 16384 samples")
    result = finite_aperture.solve(**dict(job, plane=dict(plane, wavelength_nm=wavelength)))
    if result["output_z_nm"] != start_nm:
        raise ValueError("aperture output must coincide with start_nm")
    field, h = result["plane"], result["H_A_m"]
    dx, dy = field["dx_nm"], field["dy_nm"]
    x, y = result["origin_nm"]
    samples = [dict(point_nm=[x-axis[0]+i*dx, y-axis[1]+j*dy], weight_nm2=dx*dy,
                    E_V_m=[ex, field["ey"][j][i]], H_A_m=[h["x"][j][i], h["y"][j][i]])
               for j, row in enumerate(field["ex"]) for i, ex in enumerate(row)]
    return dict(source=result["source"], samples=samples), result



def solve(*, source, parameters, frequency_Hz, left, right, reference_ohm, start_nm=0):
    """Use literal 'dark' only for a known unexcited incident port."""
    names = parameters.get("modes")
    if not isinstance(names, list):
        raise ValueError("specify a fixed fiber mode list")
    channels = [side+name for side in ("L:", "R:") for name in names]
    report = path_ports.solve(source=source, channels=channels, frequencies_Hz=[frequency_Hz],
                              model="fiber", parameters=parameters, reference_ohm=reference_ohm,
                              start_nm=start_nm)
    row = report["samples"][0]
    if row["S"] is None:
        return dict(status="unavailable_mode", report=report, receiver=None)
    guide = {key: parameters[key] for key in ("radius_nm", "n_core", "n_clad")}
    projections = {}
    incident = []
    aperture = None
    if isinstance(left, dict) and "aperture" in left:
        left, aperture = _aperture(left, row["wavelength_nm"], start_nm)
    for side, trace, direction in (("left", left, "forward"), ("right", right, "backward")):
        if trace == "dark":
            projections[side] = "dark"
            incident.extend([[0,0] for _ in names])
            continue
        if (not isinstance(trace, dict) or not {"source", "samples"} <= trace.keys()
                or trace.keys() - {"source", "samples", "disk_window"}):
            raise ValueError("supply sourced weighted E,H samples or explicit dark at each end")
        result = kernel(dict(task="fiberport", wavelength_nm=row["wavelength_nm"],
                             include_higher=True, **guide, **trace))["result"]
        projections[side] = result
        incident.extend(result[direction][result["mode_names"].index(name)] for name in names)
    line = dict(frequency_Hz=frequency_Hz, incident=incident)
    output = dict(report=report, projections=projections, line=line, receiver=None)
    if aperture is not None:
        output["aperture"] = aperture
    if not any(complex(*z) for z in incident):
        return dict(output, status="zero_projection")
    output["receiver"] = port_receiver.solve(
        report=report, source=source, channels=channels, reference_planes_nm=row["reference_planes_nm"],
        phase="exp(-iwt)", power_unit="W", lines=[line])
    return dict(output, status="projected")


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
