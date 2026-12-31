"""Stream one trusted screens archive plane as CSV using only the standard library."""
import argparse
import csv
import hashlib
import io
import json
import sys
from zipfile import ZipFile


def _select(path, name, step, mode, port):
    with ZipFile(path) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        if manifest["schema"] != "os-photonics/archive/1":
            raise ValueError("unknown format")
        entries = [e for e in manifest["entries"] if e.get("id") == name and "sha256" in e]
        if len(entries) != 1:
            raise ValueError("expected one solved case")
        entry = entries[0]
        raw = archive.read(str(entry["line"])+".json")
        if hashlib.sha256(raw).hexdigest() != entry["sha256"]:
            raise ValueError("record digest mismatch")
    data = json.loads(raw)
    request, plane = data["input"], data["result"]
    x0 = y0 = z0 = 0
    if port is not None and request.get("utility") != "field_coupler":
        raise ValueError("--port is only valid for field_coupler")
    if request.get("utility") == "field_coupler":
        if mode is not None or type(port) is not int or port not in (0, 1) or plane["ports"] is None:
            raise ValueError("expected a propagated coupler and --port 0 or 1")
        x0, y0 = plane["target_origin_nm"]
        selected = plane["ports"][port]
        request, plane = selected["request"], selected["output"]
    elif request.get("utility") in ("field_relay", "field_csv"):
        if mode is not None or plane["output"] is None:
            raise ValueError("expected a propagated single field")
        if request["utility"] == "field_relay":
            x0, y0 = plane["target_origin_nm"]
            z0 = plane.get("image_z_nm", 0)
        else:
            x0, y0 = plane.get("origin_nm", [0, 0])
            z0 = plane["input_z_nm"]
        request, plane = plane["request"], plane["output"]
    elif request.get("utility") == "screen_power":
        if mode is None or step is None:
            raise ValueError("screen_power requires --mode and --step")
        x0, y0 = plane.get("target", {}).get("origin_nm", [0, 0])
        plane = next((m for m in plane["modes"] if m["id"] == mode), None)
        if plane is None:
            raise ValueError("unknown mode")
        request = dict(request["arguments"], wavelength_nm=plane["wavelength_nm"],
                       field_unit_v_m=plane["field_unit_v_m"])
    elif request.get("task") != "screens" or mode is not None:
        raise ValueError("expected screens, field_relay, field_csv or screen_power with a mode")
    if step is not None:
        plane = next((p for p in plane["saved"] if p["step"] == step), None)
        if plane is None:
            raise ValueError("step was not saved")
    return request, plane, x0, y0, z0, entry["sha256"]


def _rows(request, plane, x0, y0, z0, digest):
    scale = request.get("field_unit_v_m")
    yield ["wavelength_nm", "x_nm", "y_nm", "z_nm", "component", "real", "imag", "unit"]
    for key in (["field"] if "field" in plane else ["ex", "ey", "ez"]):
        for y, row in enumerate(plane[key]):
            for x, (a, b) in enumerate(row):
                yield [request["wavelength_nm"], x0+x*request["dx_nm"], y0+y*request["dy_nm"],
                       z0+plane["z_nm"], key, a*(scale or 1), b*(scale or 1),
                       "peak_V/m" if scale else "input_units"]


def read(path, name, step=None, mode=None, port=None):
    yield from _rows(*_select(path, name, step, mode, port))


def restart(path, name, step=None, mode=None, port=None):
    """Create field_csv arguments including the host at the selected plane."""
    selection = _select(path, name, step, mode, port)
    request, plane, x0, y0, _, digest = selection
    host = request.get("n", 1)
    for screen in request["steps"][:None if step is None else step+1]:
        if "stack" in screen:
            host = screen["stack"].get("exit_n", host)
    grid = plane.get("ex", plane.get("field"))
    stream = io.StringIO(newline="")
    csv.writer(stream).writerows(_rows(*selection))
    return dict(source=f"archive record {digest} step={step} mode={mode} port={port}",
                kind="simulated", phase="exp(-iwt)", text=stream.getvalue(),
                shape=[len(grid), len(grid[0])], origin_nm=[x0, y0], n=host,
                dx_nm=request["dx_nm"], dy_nm=request["dy_nm"], steps=[dict(gap_nm=0)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("name")
    parser.add_argument("--step", type=int)
    parser.add_argument("--mode")
    parser.add_argument("--port", type=int, choices=[0, 1])
    parser.add_argument("--restart", action="store_true", help="emit field_csv JSON with a zero gap")
    args = parser.parse_args()
    params = args.path, args.name, args.step, args.mode, args.port
    if args.restart:
        print(json.dumps(restart(*params), allow_nan=False))
    else:
        csv.writer(sys.stdout).writerows(read(*params))
