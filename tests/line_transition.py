"""Finite transition error for the first three signed side monitors."""
from os_photonics.line_monitor import transition_errors

for r in (.001, .2, .25, .4, 1):
    bounds = transition_errors(half_width=r, gap=0)
    for value, exact in zip(bounds, (1., r/4, 4*r*r/27)):
        assert exact <= value <= exact+4e-15
    for gap in (.05, .23, .5):
        limits = transition_errors(half_width=r, gap=gap)
        for i in range(101):
            x = gap+(1-gap)*i/100
            for j, error in enumerate(limits):
                assert x**j*max(0, 1-x/r) <= error
assert transition_errors(half_width=.2, gap=.23) == [0, 0, 0]
for width, gap in ((-1, 0), (1, 1.1), (0, False), (float("nan"), .5)):
    try:
        transition_errors(half_width=width, gap=gap)
    except ValueError:
        continue
    raise AssertionError((width, gap))
