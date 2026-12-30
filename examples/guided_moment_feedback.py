"""Feedback test in a finite space-time grid with exact depth deposition."""
from guided_smooth import setup
from os_photonics.guided_moment_feedback import moment_feedback


if __name__ == "__main__":
    for ratio in (.1, .5):
        for degree in (2, 4, 8):
            r = moment_feedback(**setup(ratio, 16, 3), modes=1024, phases=64, order=12, steps=200,
                                tolerance_K=1e-10, radius_K=1e-5, degree=degree)
            print(ratio, degree, r, flush=True)
