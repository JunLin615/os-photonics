"""Save synthetic installed workflows and compare independent entry points."""
import argparse
import json
import subprocess
import sys

from os_photonics import archive, solve
from os_photonics.study import replay
from os_photonics.utilities import guide


def rows():
    utilities = ("hybrid_mechanics", "camera_readout", "hybrid_bend", "hybrid_band", "aperture_tiles", "aperture_return",
                 "hybrid_facet", "aperture_camera", "aperture_sampling", "aperture_fringe",
                 "open_path", "open_facet", "aperture_path", "coating_manifest",
                 "coating_lot", "coating_record", "field_csv", "screen_power", "touchstone",
                 "slab_path", "vector_path", "port_receiver", "cubepolar",
                 "fiber_lines", "fiber_path", "path_ports", "fiber_trace", "field_relay",
                 "field_coupler", "finite_aperture")
    for key in utilities:
        yield dict(id=key, request=dict(utility=key, arguments=guide(key)["example"]),
                   paths=[["output_z_nm"]] if key == "finite_aperture" else [["status"]])
    examples = solve({"task": "examples"})
    for key in ("array_patch", "coating_batch", "supplier_receiver", "screens"):
        yield dict(id=key, request=examples[key],
                   paths=[["z_nm"]] if key == "screens" else [["status"]])


def verify(filename):
    for entry in archive.index(filename)["entries"]:
        if not entry["ok"]:
            raise ValueError(entry)
        key = entry["id"]
        record = archive.read(filename, key)
        check = replay(record, atol=0, rtol=0)
        if not check["matches"]:
            raise ValueError((key, check["first_differences"]))
        if "utility" in entry:
            args = record["input"]["arguments"]
            module = guide(entry["utility"])["module"]
            raw = subprocess.check_output([sys.executable, "-I", "-m", module],
                                          input=json.dumps(args), text=True)
            if json.loads(raw) != record["result"]:
                raise ValueError(f"CLI differs for {key}")
        print(key, entry["selected"][0]["value"], check["compared_numbers"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filename")
    args = parser.parse_args()
    archive.write(args.filename, rows(), source="synthetic installed examples")
    verify(args.filename)
