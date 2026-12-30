"""Shifted harmonic recovery at a fixed drive and over coefficient boxes."""
import json
from os_photonics.guided_thermal_report import example
from os_photonics.guided_recovery import weighted_recovery


def compare(mean, fraction, ratio, error=None):
    data = dict(example("recovery"), cells=2048, phases=1024, incident_W=mean,
                peak_W=mean*fraction, frequency_Hz=ratio*1000**.5/4e-4,
                iterations=60, weight_steps=6, drive_errors_W=None if error is None else [error]*3)
    del data["source"], data["method"]
    result = weighted_recovery(**data)
    print(json.dumps(dict(mean=mean, fraction=fraction, error=error, result=result), allow_nan=False), flush=True)


if __name__ == "__main__":
    for f in (.2, .45, .5):
        compare(.6, f, 1.75)
    for e in (.0001, .001, .005):
        compare(.6, .45, 1.75, e)
    compare(.12, .4, .3)
