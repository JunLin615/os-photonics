"""Frozen high-minus-low correction with a new untruncated residual test."""
from guided_smooth import setup
from os_photonics.guided_moment_continuous import continuous_feedback


if __name__ == "__main__":
    for m in (16384, 24576):
        for ratio in (.1, .5):
            v = continuous_feedback(**setup(ratio, 16, 3), modes=1024, phases=64, order=12, degree=8,
                                    steps=200, tolerance_K=1e-10, expansion=m, strip=2.,
                                    radius_K=1e-5, corrections=1, depth_degree=24)
            print(m, ratio, v, flush=True)
