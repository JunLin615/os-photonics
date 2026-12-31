"""Stream one trusted screens archive plane as CSV using only the standard library."""
import argparse
import csv
import hashlib
import json
import sys
from zipfile import ZipFile


def read(path, name, step=None):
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
    if request.get("task") != "screens":
        raise ValueError("expected screens")
    if step is not None:
        plane = next((p for p in plane["saved"] if p["step"] == step), None)
        if plane is None:
            raise ValueError("step was not saved")
    scale = request.get("field_unit_v_m")
    yield ["wavelength_nm", "x_nm", "y_nm", "z_nm", "component", "real", "imag", "unit"]
    for key in (["field"] if "field" in plane else ["ex", "ey", "ez"]):
        for y, row in enumerate(plane[key]):
            for x, (a, b) in enumerate(row):
                yield [request["wavelength_nm"], x*request["dx_nm"], y*request["dy_nm"],
                       plane["z_nm"], key, a*(scale or 1), b*(scale or 1),
                       "peak_V/m" if scale else "input_units"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("name")
    parser.add_argument("--step", type=int)
    args = parser.parse_args()
    csv.writer(sys.stdout).writerows(read(args.path, args.name, args.step))
