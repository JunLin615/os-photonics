"""Check point loads and extract camera_readout input with the standard library."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import fsum
from zipfile import ZipFile


def check(path, name):
    with ZipFile(path) as archive:
        index = json.loads(archive.read("manifest.json"))
        if index["schema"] not in ("os-photonics/archive/1","os-photonics/archive/2"):
            raise ValueError("unknown archive format")
        entry, = [e for e in index["entries"] if e.get("id")==name and "sha256" in e]
        payload = archive.read(f'{entry["line"]}.json')
    if sha256(payload).hexdigest()!=entry["sha256"]:
        raise ValueError("record digest mismatch")
    record = json.loads(payload)
    out = record["result"]
    if record["input"].get("utility")!="camera_readout" or "readout_input" not in out:
        raise ValueError("no equilibrium readout")
    inputs = out["readout_input"]
    thermal = out["thermal"]
    optical = thermal["optical"]
    if thermal["status"]!="converged" or any(r["fields"]["status"]!="converged" for r in out["returns"]):
        raise ValueError("unresolved equilibrium or scattering")
    settings = record["input"]["arguments"]["instrument"]["thermal"]
    if [(r["id"],r["signed_W"]) for r in optical["modes"]] != [
            (r["id"],r["signed_W"]) for r in inputs["modes"]]:
        raise ValueError("inconsistent subpixel readout")
    waves = {m["id"]:m["wavelength_nm"] for m in optical["reference"]["modes"]}
    loads = []
    for key,modes in [("conversion",inputs["modes"]),("blocker",optical.get("blocker",{}).get("modes",[]))]:
        if not modes:
            continue
        table = {b["wavelength_nm"]:b for b in settings[key]["bands"]}
        size = len(modes[0]["signed_W"])
        parts = [[] for _ in range(size)]
        for m in modes:
            if waves[m["id"]]!=m["wavelength_nm"] or len(m["signed_W"])!=size or min(m["signed_W"])<0:
                raise ValueError("invalid spectral or spatial coverage")
            b = table[m["wavelength_nm"]]
            for terms,power in zip(parts,m["signed_W"]):
                terms.append(power*b["absorptance"]*b["heat_fraction"])
        loads.extend(map(fsum,parts))
    returned = optical["joint_heat"] if "blocker" in optical else optical["material_conversion"]["heat"]
    if len(loads)!=len(returned["power_W"]) or len(loads)!=len(thermal["input_heat"]["power_W"]):
        raise ValueError("point count mismatch")
    return dict(record_sha256=entry["sha256"],returned_W=fsum(loads),
                absolute_difference_W=fsum(abs(a-b) for a,b in zip(loads,returned["power_W"])),
                iterate_difference_W=fsum(abs(a-b) for a,b in zip(loads,thermal["input_heat"]["power_W"])),
                acceptance=out["acceptance"]),inputs


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("id")
    parser.add_argument("--extract",action="store_true")
    args = parser.parse_args()
    report,inputs = check(args.archive,args.id)
    print(json.dumps(inputs if args.extract else report,allow_nan=False))
