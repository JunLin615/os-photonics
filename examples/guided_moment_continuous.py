"""Test finite centers with continuous time and all thermal spatial modes."""
from guided_smooth import setup
from os_photonics.guided_moment_continuous import continuous_feedback


if __name__ == "__main__":
    for ratio in (.1, .5):
        for b in (1.5, 2.):
            for m in (1024, 4096):
                for r in (.01, 1e-5):
                    v = continuous_feedback(**setup(ratio, 16, 3), modes=1024, phases=64, order=12,
                                            steps=200, tolerance_K=1e-10, degree=8,
                                            strip=b, expansion=m, radius_K=r)
                    print(ratio, b, m, r, v, flush=True)
