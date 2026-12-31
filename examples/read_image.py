"""Read a trusted tilted camera archive using only the Python standard library."""
import argparse
import csv
import hashlib
import json
import sys
from zipfile import ZipFile


def read(path, name):
    with ZipFile(path) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        if manifest["schema"] != "os-photonics/archive/1":
            raise ValueError("unknown archive format")
        matches = [row for row in manifest["entries"] if row.get("id") == name and "sha256" in row]
        if len(matches) != 1:
            raise ValueError("expected one saved camera case")
        entry = matches[0]
        raw = archive.read(str(entry["line"])+".json")
    if hashlib.sha256(raw).hexdigest() != entry["sha256"]:
        raise ValueError("record digest mismatch")
    record = json.loads(raw)
    if record["input"].get("utility") != "aperture_camera":
        raise ValueError("expected aperture_camera")
    return dict(source=manifest["source"], project=manifest.get("project"), id=name,
                sha256=entry["sha256"], **record)


def _mode(record, name):
    modes = record["result"]["modes"]
    for mode in modes:
        if mode["id"] == name:
            return mode["path"]["steps"]
    raise ValueError("unknown camera mode")


def restart(record, mode, step):
    steps = _mode(record, mode)
    if not 0 <= step < len(steps)-1:
        raise ValueError("choose a saved intermediate stop")
    inputs = record["input"]["arguments"]["modes"]
    original = next(m["path"] for m in inputs if m["id"] == mode)
    return dict(source=original["source"]+f' from {record["sha256"]} mode={mode} step={step}',
                frame=steps[step]["frame"], plane=steps[step]["plane"],
                steps=original["steps"][step+1:])


def fields(record, mode, step):
    steps = _mode(record, mode)
    if step is None:
        step = len(steps)-1
    if not 0 <= step < len(steps):
        raise ValueError("unknown image step")
    obs = steps[step]
    frame, plane = obs["frame"], obs["plane"]
    u, v, w = frame["u"], frame["v"], obs["normal"]
    axes = list(zip(u, v, w))
    yield ["record_sha256", "mode", "step", "wavelength_nm", "row", "column",
           "x_nm", "y_nm", "z_nm", "phase", "component", "real", "imag", "unit"]
    for j, row in enumerate(plane["ex"]):
        for i, ex in enumerate(row):
            xyz = [o+i*plane["dx_nm"]*a+j*plane["dy_nm"]*b
                   for o,a,b in zip(frame["origin_nm"],u,v)]
            electric = [ex, plane["ey"][j][i], obs["ez_V_m"][j][i]]
            magnetic = [obs["H_A_m"][k][j][i] for k in "xyz"]
            for prefix, data, unit in (("E",electric,"peak_V/m"),("H",magnetic,"peak_A/m")):
                for key, axis in zip("xyz", axes):
                    value = sum(a*complex(*p) for a,p in zip(axis,data))
                    yield [record["sha256"], mode, step, plane["wavelength_nm"], j, i, *xyz,
                           "exp(-iwt)", prefix+key, value.real, value.imag, unit]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("id")
    parser.add_argument("--mode")
    parser.add_argument("--step", type=int)
    parser.add_argument("--restart", action="store_true")
    args = parser.parse_args()
    record = read(args.archive, args.id)
    if args.restart:
        if args.mode is None or args.step is None:
            parser.error("restart needs --mode and --step")
        print(json.dumps(restart(record, args.mode, args.step), allow_nan=False))
    elif args.mode is not None:
        csv.writer(sys.stdout).writerows(fields(record, args.mode, args.step))
    elif args.step is not None:
        parser.error("--step needs --mode")
    else:
        report = record["result"]
        print(json.dumps(dict(source=record["source"], project=record["project"], sha256=record["sha256"],
                              id=record["id"], observation={k:v for k,v in report.items() if k != "modes"},
                              inputs=record["input"]["arguments"]), allow_nan=False))
