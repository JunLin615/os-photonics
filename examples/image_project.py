"""Archive and replay an offline tilted-camera comparison with predeclared limits."""
import argparse
import json
from pathlib import Path

from os_photonics import archive, project
from os_photonics.utilities import guide


def synthetic():
    cases = {}
    for name in ("nominal", "attenuated", "missing_red"):
        case = guide("aperture_camera")["example"]
        case["criterion"] = dict(holdout_ids=["blind"], max_chi2=4)
        if name == "attenuated":
            for mode in case["modes"]:
                mode["path"]["steps"][0]["mask"] = [[[.5, 0]]]
        if name == "missing_red":
            del case["response"]
        cases[name] = case
    return dict(name="synthetic tilted camera", source="synthetic fixed frame and two candidate optics",
                cases=cases)


def save(filename, revision, *, name, source, cases):
    if not isinstance(cases, dict) or not cases or any(not c.get("criterion") for c in cases.values()):
        raise ValueError("supply named aperture_camera requests each with an explicit criterion")
    rows = (dict(id=key, request=dict(utility="aperture_camera", arguments=case),
                 paths=[["signed_active_W"], ["acceptance"], ["missing_modes"]])
            for key, case in cases.items())
    archive.write(filename, rows, source=source,
                  project=dict(name=name, revisions={"os-photonics": revision}))


def review(filename):
    manifest = archive.index(filename)
    if not manifest["entries"] or any(row.get("utility") != "aperture_camera" and row["ok"]
                                      for row in manifest["entries"]):
        raise ValueError("expected an image project")
    return dict(source=manifest["source"], environment=project.compare(manifest),
                entries=manifest["entries"], replay=list(archive.replay(filename, atol=0, rtol=0)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("--revision", help="Create a new archive from this declared installation commit")
    parser.add_argument("--input", type=Path, help="JSON with name, source and cases keyed by ID")
    args = parser.parse_args()
    if args.revision:
        data = json.loads(args.input.read_text(encoding="utf-8")) if args.input else synthetic()
        save(args.archive, args.revision, **data)
    elif args.input:
        parser.error("--input needs --revision")
    report = review(args.archive)
    print(json.dumps(report, indent=2, allow_nan=False))
    sys_exit = 0 if all(r["ok"] for r in report["replay"]) else 1
    raise SystemExit(sys_exit)
