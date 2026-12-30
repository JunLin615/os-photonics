"""Read shot_probes JSONL for installed calibration replay. #1110 comment 8228674646."""
import sys
import json
from os_photonics.probe_counts import calibrate
from os_photonics.utilities import guide

if __name__ == "__main__":
    args = guide("probe_counts")["example"]
    for row in map(json.loads, sys.stdin):
        if row["order"] != 10 or row["error"] or not row["photons"]:
            continue
        request = dict(args, source="shot_probes synthetic replay", wavelength_nm=row["wave"],
                       band_deg=row["band"], photons=row["photons"], counts=row["counts"],
                       phase_error_rad=row["phase"])
        out = calibrate(**request)
        assert [v["radius"] for v in out["probes"]] == row["radii"]
        print(json.dumps(dict(basis=row["basis"], request=request, result=out), allow_nan=False))
