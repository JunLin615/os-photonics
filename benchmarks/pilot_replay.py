"""Read pilot_phase JSONL and check installed port calibration."""
import json
import sys
from os_photonics.probe_counts import calibrate
from os_photonics.utilities import guide

if __name__ == "__main__":
    args = guide("probe_counts")["example"]
    for item in map(json.loads, sys.stdin):
        if item["order"] != 10 or item["error"]:
            continue
        monitor = dict(unit=True, synchronous=True, paired_rotation=True,
                       counts=item["pilot_counts"], photons=item["pilot_photons"],
                       differential_rad=item["phase"])
        request = dict(args, monitor=monitor, counts=item["counts"], photons=item["photons"],
                       source="synthetic synchronous pilot", band_deg=item["band"],
                       wavelength_nm=item["wave"], phase_error_rad=0)
        result = calibrate(**request)
        assert result["status"] == "outer_bound"
        assert [v["radius"] for v in result["probes"]] == item["radii"]
        assert [v["pilot_half_rad"] for v in result["probes"]] == item["pilot_half_rad"]
        print(json.dumps(dict(request=request, result=result), allow_nan=False))
