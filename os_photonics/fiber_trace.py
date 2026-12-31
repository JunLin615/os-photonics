"""Drive a matched fiber from weighted tangential traces at both ends."""
import json
from cmath import exp
from math import isfinite, pi
import sys

from . import aperture_path, finite_aperture, path_ports, port_receiver, solve as kernel


def _aperture(trace, wavelength, start_nm):
    if set(trace) not in ({"aperture", "axis_nm"}, {"aperture_path", "axis_nm"}):
        raise ValueError("supply aperture or aperture_path and fiber axis_nm")
    axis = trace["axis_nm"]
    if (not isinstance(axis, list) or len(axis) != 2 or
            any(type(x) not in (float, int) or not isfinite(x) for x in axis)):
        raise ValueError("axis_nm must give finite x,y coordinates")
    oriented = "aperture_path" in trace
    job = trace["aperture_path" if oriented else "aperture"]
    plane = job["plane"]
    if "ex" not in plane or "wavelength_nm" in plane:
        raise ValueError("supply a vector aperture plane without wavelength, set by frequency_Hz")
    shape = job["steps"][-1]["shape"] if oriented else job["shape"]
    if shape[0]*shape[1] > 16384:
        raise ValueError("fiberport accepts up to 16384 samples")
    request = dict(job, plane=dict(plane, wavelength_nm=wavelength))
    if oriented:
        result = aperture_path.solve(**request)
        end = result["steps"][-1]
        frame = end["frame"]
        origin = [o+axis[0]*u+axis[1]*v for o,u,v in zip(frame["origin_nm"], frame["u"], frame["v"])]
        result["fiber_frame"] = dict(frame, origin_nm=origin, normal=end["normal"], start_nm=start_nm)
        x, y = 0, 0
    else:
        end = result = finite_aperture.solve(**request)
        if result["output_z_nm"] != start_nm:
            raise ValueError("aperture output must coincide with start_nm")
        x, y = result["origin_nm"]
    field, h = end["plane"], end["H_A_m"]
    dx, dy = field["dx_nm"], field["dy_nm"]
    samples = [dict(point_nm=[x-axis[0]+i*dx, y-axis[1]+j*dy], weight_nm2=dx*dy,
                    E_V_m=[ex, field["ey"][j][i]], H_A_m=[h["x"][j][i], h["y"][j][i]])
               for j, row in enumerate(field["ex"]) for i, ex in enumerate(row)]
    return dict(source=result["source"], samples=samples), result



def _planes(parameters, wavelength, incident, points_nm, distances_nm):
    """Reconstruct selected modes on parallel cross sections, in fiber coordinates."""
    length = parameters["length_nm"]
    if (not isinstance(points_nm, list) or not points_nm or not isinstance(distances_nm, list)
            or not distances_nm or any(type(d) not in (int, float) or not 0 <= d <= length
                                      for d in distances_nm)):
        raise ValueError("supply transverse points and distances inside the path")
    guide = {k: parameters[k] for k in ("radius_nm", "n_core", "n_clad")}
    guide.update(wavelength_nm=wavelength, points_nm=points_nm)
    names = parameters["modes"]
    queries = [dict(guide, task="fiberhe", polarization_rad=angle)
               for name, angle in (("HE11_x", 0), ("HE11_y", pi/2)) if name in names]
    if any(name in names for name in ("TE01", "TM01")):
        queries.append(dict(guide, task="fiberhigher"))
    modes = {}
    for query, response in zip(queries, kernel(queries)):
        data = response["result"]
        if query["task"] == "fiberhe":
            modes["HE11_y" if query["polarization_rad"] else "HE11_x"] = data
        else:
            modes.update({m["name"]: m for m in data["modes"]})
    loss = parameters.get("alpha_power_m_inv", 0)*.5e-9
    planes = []
    for d in distances_nm:
        coefficients = []
        for j, name in enumerate(names):
            exponent = complex(-loss, modes[name]["beta_rad_per_nm"])
            a = complex(*incident[j])*exp(exponent*d)
            b = complex(*incident[j+len(names)])*exp(exponent*(length-d))
            coefficients.append((a+b, a-b))
        samples = []
        for i, point in enumerate(points_nm):
            e, h = [0j]*3, [0j]*3
            for name, (even, odd) in zip(names, coefficients):
                field = modes[name]["fields"][i]
                # Under z reflection E is polar and H axial.
                for k in range(3):
                    e[k] += (odd if k == 2 else even)*complex(*field["E_V_m"][k])
                    h[k] += (even if k == 2 else odd)*complex(*field["H_A_m"][k])
            samples.append(dict(point_nm=point, E_V_m=[[v.real,v.imag] for v in e],
                                H_A_m=[[v.real,v.imag] for v in h],
                                flux_z_W_m2=.5*(e[0]*h[1].conjugate()-e[1]*h[0].conjugate()).real))
        planes.append(dict(distance_nm=d, samples=samples))
    json.dumps(planes, allow_nan=False)
    return planes


def solve(*, source, parameters, frequency_Hz, left, right, reference_ohm, start_nm=0,
          points_nm=None, distances_nm=None):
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
    if isinstance(left, dict) and {"aperture", "aperture_path"} & left.keys():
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
    if points_nm is not None or distances_nm is not None:
        output["planes"] = _planes(parameters, row["wavelength_nm"], incident, points_nm, distances_nm)
    if not any(complex(*z) for z in incident):
        return dict(output, status="zero_projection")
    output["receiver"] = port_receiver.solve(
        report=report, source=source, channels=channels, reference_planes_nm=row["reference_planes_nm"],
        phase="exp(-iwt)", power_unit="W", lines=[line])
    return dict(output, status="projected")


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
