"""Read one trusted fiber_trace plane without the solver or optional packages."""
import argparse
import csv
import hashlib
import json
from math import isfinite
from pathlib import Path
import sys
from zipfile import ZipFile


def read(path, name, index):
    with ZipFile(path) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        if manifest["schema"] != "os-photonics/archive/1":
            raise ValueError("unknown archive")
        rows = [r for r in manifest["entries"] if r.get("id") == name and "sha256" in r]
        if len(rows) != 1:
            raise ValueError("expected a saved case")
        row = rows[0]
        data = archive.read(str(row["line"])+".json")
        if hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise ValueError("record digest mismatch")
    record = json.loads(data)
    if record["input"].get("utility") != "fiber_trace" or "planes" not in record["result"]:
        raise ValueError("need a fiber_trace record with reconstructed planes")
    planes = record["result"]["planes"]
    if not 0 <= index < len(planes):
        raise ValueError("unknown plane")
    job = record["input"]["arguments"]
    plane = planes[index]
    return dict(source=job["source"], sha256=row["sha256"], phase="exp(-iwt)",
                frequency_Hz=job["frequency_Hz"], parameters=job["parameters"],
                z_nm=job.get("start_nm", 0)+plane["distance_nm"], **plane)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("case")
    parser.add_argument("index", type=int)
    parser.add_argument("--csv", action="store_true")
    parser.add_argument("--areas", type=Path, help="JSON list of area weights in nm² for projection")
    args = parser.parse_args()
    plane = read(args.archive, args.case, args.index)
    if args.areas:
        weights = json.loads(args.areas.read_text(encoding="utf8"))
        if (not isinstance(weights, list) or len(weights) != len(plane["samples"])
                or any(type(v) not in (int,float) or not isfinite(v) or v <= 0 for v in weights)):
            parser.error("need one positive area in nm² per sample")
        for sample, weight in zip(plane["samples"], weights):
            sample["weight_nm2"] = weight
    if not args.csv:
        print(json.dumps(plane, allow_nan=False))
        return
    out = csv.writer(sys.stdout)
    fields = [f"{symbol}{axis}_{part}_{unit}" for symbol,unit in (("E","V_m"),("H","A_m"))
              for axis in "xyz" for part in ("real","imag")]
    out.writerow(["sha256","frequency_Hz","phase","x_nm","y_nm","z_nm","weight_nm2",*fields,"flux_z_W_m2"])
    for s in plane["samples"]:
        values = [v for pair in s["E_V_m"]+s["H_A_m"] for v in pair]
        out.writerow([plane["sha256"],plane["frequency_Hz"],plane["phase"],*s["point_nm"],
                      plane["z_nm"],s.get("weight_nm2"),*values,s["flux_z_W_m2"]])


if __name__ == "__main__":
    main()
