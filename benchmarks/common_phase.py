"""Read shot_probes JSON lines. #1110 comment 8228488461."""
import json
import sys
import numpy as np
from os_photonics.probe_counts import common_phase, infer
from os_photonics.shared_reference import assess
from shot_probes import study
from flint import ctx


def rows(data):
    for item in data:
        if not item["photons"] or item["error"] or item["phase"]:
            continue
        wave = item["wave"]
        for residual in (0., 1e-6, 1e-5):
            counts = item["counts"]
            fit = infer(counts=counts, photons=item["photons"], alpha=.005,
                        phase_error_rad=residual)
            shots = (item["photons"], residual, counts, np.asarray(fit["centers"]),
                     np.asarray(fit["errors"]), item["covered"])
            for record in study(wave, item["basis"], tuple(item["band"]), item["order"], shots):
                for half in (1e-5, 1e-3):
                    disks = []
                    for field in record["fields"]:
                        a, e = common_phase(center=complex(*field["center"]),
                                            radius=field["radius"], half_rad=half)
                        for angle in (-half, -.37*half, 0, half):
                            assert abs(a*np.exp(1j*angle)-a)+field["radius"] <= e+8*np.spacing(abs(a))
                        disks.append([(a, e+.001*(abs(a)+e)+record["error"]*field["norm"])])
                    tests = [assess(first=disks[0], second=disks[1], wavelength_nm=wave, efficiency=.7,
                                    seconds=s, dark_s=10, reference_W=1e-15, reference_error=.001)
                             for s in (100, 1000)]
                    yield dict(record, tests=tests, common_rad=half)


if __name__ == "__main__":
    with ctx.workprec(192):
        for row in rows(map(json.loads, sys.stdin)):
            print(json.dumps(row, allow_nan=False), flush=True)
