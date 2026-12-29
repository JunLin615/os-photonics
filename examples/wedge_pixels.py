"""Compare a reflecting air wedge to an independently integrated square pupil."""
from math import pi, sin
import json

from os_photonics import solve

pitch = 60e-6  # lambda*f/L, 600 nm, f=0.1 m, L=1 mm
example = solve(dict(task="examples"))["coatedpupil"]


def reference(offset, steps=4096):
    def density(u):
        return (sin(pi*u)/(pi*u))**2 if u else 1
    return sum(density(offset-0.5+(i+0.5)/steps) for i in range(steps))/steps


def detector(n, m, ramp):
    def axis(k):
        return [pitch*(i/m-k/2) for i in range(k*m+1)]
    uv = [((i+0.5)/n, (j+0.5)/n) for i in range(n) for j in range(n)]
    request = dict(example, points_m=[[(u-0.5)*0.001, (v-0.5)*0.001, 0] for u, v in uv],
                   opd_m=[0]*len(uv), area_m2=[1e-6/n**2]*len(uv),
                   thickness_nm=[[300*u if ramp else 0] for u, v in uv],
                   x_m=axis(3), y_m=axis(1))
    image = solve(request)["result"]
    assert abs(image["reflected_W"]-0.04) < 1e-12
    assert image["psf"]["peak_xy_m"] == [pitch if ramp else 0, 0]
    result = solve(dict(task="detector", source="synthetic", power_W=image["psf_power_W"],
                        psf=image["psf"], center_m=[0, 0], shape=[1, 3],
                        pitch_m=[pitch]*2, active_m=[pitch]*2))["result"]
    powers = result["pixel_W"][0]
    exact = [0.04*reference(i-int(ramp))*reference(0) for i in (-1, 0, 1)]
    error = max(abs(a-b) for a, b in zip(powers, exact))
    print(json.dumps(dict(pupil_n=n, focal_samples_per_pitch=m, ramp=ramp,
                          pixel_W=powers, reference_W=exact, max_error_W=error)))
    return powers, error


if __name__ == "__main__":
    baseline, flat_error = detector(32, 16, False)
    last = None
    for m in (4, 8, 16):
        pixels, error = detector(2*m, m, True)
        if last is not None:
            assert 3.5 < last/error < 4.5
        last = error
    assert max(error, flat_error) < 0.00006
    assert pixels[1] < baseline[1]*0.11
    assert abs(pixels[2]-baseline[1]) < 1e-12
