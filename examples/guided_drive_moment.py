"""Depth moments of signed harmonic absorption in a synthetic film."""
import json
from os_photonics.guided_thermal_report import assess, example


def check(mean, peak, order=12):
    for cells in ((512, 2048) if order == 12 else (2048,)):
        data = dict(example("weighted"), incident_W=mean, peak_W=peak,
                    cells=cells, phases=cells//2, interpolate=True, moment=True,
                    order=order, samples=64 if order == 12 else 128)
        row = assess(**data)
        print(json.dumps(dict(mean=mean, peak=peak, cells=cells, order=order,
                              status=row["status"], radius_K=row["weighted_radius_K"],
                              actual_K=row["physical_front_peak_K"],
                              auxiliary_K=row.get("projected_only_front_peak_K"))), flush=True)


if __name__ == "__main__":
    for fraction in (.2, .45, .5, .6):
        check(.6, .6*fraction)
    check(.599, .299)
    check(.599, .299, 24)
