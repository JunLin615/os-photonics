"""Signed temperature comparisons after aligning sinusoidal peaks."""
from os_photonics.guided_thermal_report import assess, example


def compare(fraction, errors):
    for n in (512, 2048):
        spec = dict(example("weighted"), peak_W=.6*fraction, cells=n, phases=n//2, drive_errors_W=errors)
        row = assess(**dict(spec, align_peak=True))
        print(fraction, n, errors, row["status"], row["physical_front_peak_K"],
              row.get("projected_only_front_peak_K"), row.get("amplitude_error_W"), flush=True)


if __name__ == "__main__":
    for f in (.2, .45, .5, .6):
        for e in (1e-4, 1e-3):
            compare(f, [e]*3)
    for f in (.45, .5):
        compare(f, [0., 0., .005])
