"""Reachable corners under simultaneous quadrature and mean uncertainty."""
import json
from os_photonics.guided_thermal_report import example
from os_photonics.guided_drive_region import region


if __name__ == "__main__":
    for f in (.45, .5):
        for e in (.001, .005):
            settings = dict(example("weighted"), cells=2048, phases=1024, peak_W=.6*f,
                            drive_errors_W=[e]*3, partitions=[2, 2] if (f, e) == (.45, .001) else [0, 0])
            del settings["source"], settings["method"]
            print(json.dumps(dict(fraction=f, error_W=e, result=region(**settings)),
                             allow_nan=False), flush=True)
