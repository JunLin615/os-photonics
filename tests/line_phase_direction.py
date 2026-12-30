"""Independent positive scale changes and zero-direction guard."""
from os_photonics.line_phase_direction import directions

args = dict(counts=[[10**9, 10**9, 0, 2*10**9]], pilot_counts=[[2*10**8, 0, 10**8, 10**8]],
            photons=50, pilot_photons=100, alpha=.001, differential_rad=0)
out = directions(**args)
assert out["status"] == "outer_bound"
assert abs(out["centers"][0]-1j) <= out["errors"][0] < .01
assert directions(**dict(args, photons=1, pilot_photons=10**12)) == out
assert directions(**dict(args, counts=[[0]*4]))["status"] == "unresolved"
assert directions(**dict(args, pilot_counts=[[50]*4]))["status"] == "unresolved"
for bad in (dict(photons=0), dict(timing={}), dict(differential_rad=-1)):
    try:
        directions(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

wide = directions(**args, arm_errors=dict(efficiency_ppm=100, dark_difference=100))
assert wide["errors"][0] > out["errors"][0]
for bad in (dict(efficiency_ppm=10**6, dark_difference=0),
            dict(efficiency_ppm=0, dark_difference=-1), {}):
    try:
        directions(**args, arm_errors=bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)
