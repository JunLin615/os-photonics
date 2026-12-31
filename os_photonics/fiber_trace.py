"""Drive a matched fiber from weighted tangential traces at both ends."""
import json
import sys

from . import path_ports, port_receiver, solve as kernel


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
    if not any(complex(*z) for z in incident):
        return dict(output, status="zero_projection")
    output["receiver"] = port_receiver.solve(
        report=report, source=source, channels=channels, reference_planes_nm=row["reference_planes_nm"],
        phase="exp(-iwt)", power_unit="W", lines=[line])
    return dict(output, status="projected")


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
