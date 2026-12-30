"""Recheck the unresolved closed mean-amplitude rectangle from the 12-split study."""
import json
from math import hypot
from os_photonics.guided_thermal_report import example, assess


if __name__ == "__main__":
    # The low 1/16 of mean and low half of amplitude after phase alignment.
    da = (hypot(.301, .001)-.299)/4
    data = dict(example("region"), incident_W=.5990625, peak_W=.299+da, cells=2048,
                phases=1024, interpolate=True, moment=True, drive_errors_W=[.0000625, da, 0.],
                bisections=4, amplitude_scale=.2, source="Synthetic aligned subregion at 50% nominal")
    print(json.dumps(assess(**data), allow_nan=False))
