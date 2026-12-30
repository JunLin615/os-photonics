"""Bounds on discarded deposition moments at fixed pump samples."""
from guided_smooth import setup
from guided_moment_cycle import model
from os_photonics.guided_moment_cycle import cycle_tail


if __name__ == "__main__":
    for ratio in (.1, .5):
        spec = setup(ratio, 16, 3)
        for degree in (2, 4, 8):
            row = model(spec, degree)
            result = cycle_tail(**{k: spec[k] for k in ("thermal", "length_m", "frequency_Hz", "edges")},
                                modes=1024, moments_W=row["moments_W"])
            print(ratio, degree, {k: v.max() for k, v in result.items()}, flush=True)
