"""Valley, offset cancellation, jitter and skipped start controls."""
from math import isclose
from os_photonics.guided_thermal_report import example, assess


def run():
    data = dict(example("gate_floor"), rounds=1, step_s=.5, gain=[1., 1.],
                offset_W=[0., 0.], slew_W_s=.2, readings=[[0., 2., 0., .8, 0.]])
    # P(t) = .7 + .2 |t|. Its mean on [-1,1] is .8. The
    # worst average distance from [0,.5] to this gate is 5/8.
    row = assess(**data)["comparison"]
    assert isclose(row["lower_W"][0], .675, rel_tol=1e-14)
    jitter = assess(**dict(data, readings=[[0., 2., .5, .8, 0.]]))["comparison"]
    assert isclose(jitter["lower_W"][0], .6, rel_tol=1e-14)
    bad = dict(data, readings=[[0., 1., 0., .7, .01], [0., 1., 0., .9, .01]], offset_W=[-.3, .3])
    rejected = assess(**bad)
    assert rejected["status"] == "inconsistent" and rejected["comparison"]["conflict"] == [0, 1]
    empty = assess(**dict(data, readings=[[0., 2., 0., .01, 0.]]))["comparison"]
    assert empty["status"] == "unresolved" and empty["skipped_steps"] == 1
    case = dict(data, step_s=.5, rounds=4, slew_W_s=1., readings=[[2., .01, 0., 1.4, 0.]])
    shifted = assess(**case)["comparison"]
    # The initial expectation of exclusion at 1.4 W fails. Only
    # two thermal restarts remain with this coarse time grid.
    assert shifted["skipped_steps"] == 2 and shifted["status"] == "unresolved"
    scaled = dict(case, slew_W_s=2., readings=[[2., .01, 0., 2.8, 0.]])
    shifted = assess(**scaled)["comparison"]
    assert shifted["skipped_steps"] == 2 and shifted["status"] == "exit"
    assert shifted["limit_s"] == 1.+shifted["plateau"]["limit_s"]
    for values in (dict(readings=[]), dict(gain=[0., 1.]), dict(slew_W_s=-1.)):
        try:
            assess(**dict(data, **values))
        except ValueError:
            continue
        raise AssertionError(values)


if __name__ == "__main__":
    run()
