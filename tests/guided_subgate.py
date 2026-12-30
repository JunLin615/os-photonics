"""Two endpoint exposures leave a midpoint dip."""
from math import isclose
from os_photonics.guided_thermal_report import example, assess


def check():
    data = dict(example("gate_floor"), rounds=1, step_s=1., gain=[1., 1.], offset_W=[0., 0.],
                slew_W_s=1., readings=[[0., .01, 0., .8, 0.], [1., .01, 0., .8, 0.]])
    for n in (1, 2, 3, 4, 16):
        result = assess(**dict(data, subdivisions=n))["comparison"]
        # Either endpoint can control a piece. The farthest endpoint
        # of the best piece's gate reaches ceil(n/2)/n seconds.
        expected = max(0., .8-((n+1)//2)/n)
        assert isclose(result["lower_W"][0], expected, rel_tol=1e-14)
    for n in (-1, 0, True, .5):
        try:
            assess(**dict(data, subdivisions=n))
        except ValueError:
            continue
        raise AssertionError(n)


if __name__ == "__main__":
    check()
