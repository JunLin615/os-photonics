"""Export one trusted steady state, using only standard Python."""
import argparse
import hashlib
import json
from zipfile import ZipFile


def read(filename,name):
    with ZipFile(filename) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        if manifest["schema"] not in ("os-photonics/archive/1","os-photonics/archive/2"):
            raise ValueError("unknown archive")
        matches = [(i,e) for i,e in enumerate(manifest["entries"],1) if e.get("id")==name]
        if len(matches)!=1:
            raise ValueError("expected one steady guide record")
        i,entry = matches[0]
        payload = archive.read(f"{i}.json")
        if hashlib.sha256(payload).hexdigest()!=entry["sha256"]:
            raise ValueError("guide digest mismatch")
        record = json.loads(payload)
    if record["input"]["utility"]!="hybrid_loop":
        raise ValueError("expected a guide loop")
    run = record["result"]
    if run["status"]!="converged":
        raise ValueError("cannot export steady data: "+run["status"])
    state = run["returned"]
    return dict(source=manifest["source"],physics_source=run["physics_source"],
                residual=run["history"][-1],thermal_grid=run["mapping"]["grid"],
                temperature_K=run["thermal"]["temperature_K"],solid=state.get("solid"),
                mechanical=state.get("mechanical"),report=state["report"],drive=run["output_drive"],
                power=run["output_power"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("name")
    parser.add_argument("--field",choices=["report","drive","power","mechanical","temperature_K"])
    args = parser.parse_args()
    result = read(args.file,args.name)
    print(json.dumps(result if args.field is None else result[args.field],allow_nan=False))
