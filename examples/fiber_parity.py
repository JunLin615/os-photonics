"""Equal reflected power, opposite parity at the receiving fiber."""
import json
from os_photonics import solve

samples = solve(dict(task="examples"))
base = samples["coatedpupil"]
fiber = dict(task="fiberlaunch", radius_nm=4100, n_core=1.45, n_clad=1.444)
axis = [i*0.5e-6 for i in range(-24, 25)]


def launch(n, step):
    points = [[(i+0.5-n/2)*1e-3/n, (j+0.5-n/2)*1e-3/n, 0]
              for i in range(n) for j in range(n)]
    case = dict(base, points_m=points, wavelength_nm=1550, focal_length_m=0.005,
                area_m2=[1e-6/n**2]*len(points), opd_m=[0]*len(points),
                thickness_nm=[[387.5 if step and x > 0 else 0] for x, y, z in points],
                x_m=axis, y_m=axis)
    image = solve(case)["result"]
    assert abs(image["reflected_W"]-0.04) < 1e-12
    # A PSF is normalized to its contributing power, not incident watts.
    results = solve([dict(fiber, focal=image["psf"], offset_m=[x, 0])
                     for x in (0, 4e-6, -4e-6)])
    center, right, left = [r["result"] for r in results]
    for r in (center, right, left):
        assert r["full_fraction_interval"] and not r["diagnostics"]["undersampling_warning"]
    sign = -1 if step else 1
    for a, b in zip(left["window_amplitude"], right["window_amplitude"]):
        assert abs(a-sign*b) < 1e-11
    watts = image["psf_power_W"]
    powers = [watts*r["window_coupled_fraction"] for r in (center, right)]
    print(json.dumps(dict(pupil_n=n, step=step, window_W=powers,
                          center_tail_only_W=[watts*f for f in center["full_fraction_interval"]])))
    return powers


for n in (8, 16, 24):
    even, odd = launch(n, False), launch(n, True)
    assert even[0] > 0.030 and odd[0] < 1e-24
    assert even[1] < even[0] and odd[1] > 0.009
