"""Known synthetic masks, with monitor weights independent of the masks."""
import json
from math import pi, sin, cos, sqrt
from pathlib import Path
from os_photonics.pupil_weighted import Monitor

spec = json.loads(Path(__file__).with_suffix(".json").read_text())
old = json.loads(Path(__file__).with_name("pupil_followup.json").read_text())
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
design = dict(source=spec["source"], target_nm=532, pilot_nm=600, limit=spec["limit"],
              stack=dict(layers=layers, substrate_n=1.52), levels=spec["levels"],
              target=[dict(old["cell"], incident_W=1, polarization="p")],
              tiles=spec["tiles"], angle_panels=spec["angle_panels"])
monitor = Monitor(**design)
codes = monitor.recipe()["codes"]
assert len(codes) == 2
assert all(min(row) == 0 and max(row) == 255 for row in codes.values())
assert all(p*n == 0 for p, n in zip(*codes.values()))
calibration = dict(calibration_source="synthetic normalized readings and half-code drift",
                   shift_u=old["shift_u"], shift_v=old["shift_v"],
                   weight_error=spec["weight_error"], chromatic_error=old["chromatic_error"])


def matrix(u, v):
    # Independent real characteristic matrix for local p polarization.
    h = u*u+v*v
    a, b, c, d = 1, 0, 0, 1
    for layer in layers:
        n = layer["n"]
        q = sqrt(n*n-h)
        y = n*n/q
        phi = 2*pi*layer["thickness_nm"]*q/532
        x, z = cos(phi), sin(phi)
        a, b, c, d = a*x-b*z*y, a*z/y+b*x, c*x+d*z*y, d*x-c*z/y
    air, glass = 1/sqrt(1-h), 1.52**2/sqrt(1.52**2-h)
    return 4*air*glass/((air*a+glass*d)**2+(c+air*glass*b)**2)


def image(scale):
    return [[matrix(.62+(i+.5)/1000/scale, -.04+(j+.5)/1000/scale)
             for j in range(80*scale)] for i in range(160*scale)]


def replay(grid, mask, shift):
    n = len(grid)//160
    dx, dy = [round(x*1000*n) for x in shift]
    total = 0.
    for i, column in enumerate(grid):
        if 0 <= i-dx < len(grid):
            m = mask[(i-dx)//n]
            total += m*sum(t-spec["limit"] for j, t in enumerate(column) if 0 <= j-dy < len(column))
    return total/(12800*n*n)


def reading(pattern, mask):
    # One aperture slot spans two and each duty strip spans five
    # samples of width 0.0005. All edges align exactly.
    mean = sum(pattern[i//5]*mask[i//2] for i in range(320))/(5*sum(pattern))
    error = old["reading_error"]
    return dict(gain=old["gain"], offset=old["offset"], reading=[mean-error, mean+error])


grids = [image(n) for n in (1, 2)]
cases = dict(A=([1]*50+[0]*30+[1]*30+[0]*50, (0, 0)),
             B=([0]*30+[1]*50+[0]*50+[1]*30, (0, 0)))
for name, strips in old["holdout"].items():
    cases[name] = ([m for value in strips for m in [value]*20], old["truth_shift"])
for name, (mask, shift) in cases.items():
    observations = {key: reading(pattern, mask) for key, pattern in codes.items()}
    result = monitor.assess(**calibration, readings=observations)
    truth = [replay(grid, mask, shift) for grid in grids]
    print(name, [sum(row["reading"])/2 for row in observations.values()],
          result["residual_W"], result["status"], truth)
    assert all(result["residual_W"][0] <= value <= result["residual_W"][1] for value in truth)
print(result["diagnostics"], result["registration_allowance_W"])

# Separate stress check. Duty errors depend on the shading, including
# leakage into nominally dark strips. Account for the changed reference.
for sign in (-1, 1):
    mask = cases["interrupted"][0]
    obs = {}
    for key, pattern in codes.items():
        eta = spec["weight_error"]
        duty = [max(0, min(1, pattern[i//5]/255 + (eta if mask[i//2] > .5 else -eta)*sign))
                for i in range(320)]
        actual = sum(m*mask[i//2] for i, m in enumerate(duty))/sum(duty)
        y = actual*(1+sign*.005)+sign*.002
        obs[key] = dict(gain=old["gain"], offset=old["offset"], reading=[y, y])
    shifted = [max(0, min(1, m+sign*.005)) for m in mask]
    r = monitor.assess(**dict(calibration, shift_u=[0, 0], shift_v=[0, 0]), readings=obs)
    for grid in grids:
        assert r["residual_W"][0] <= replay(grid, shifted, (0, 0)) <= r["residual_W"][1]
    for key, pattern in codes.items():
        mean = sum(pattern[i//5]*shifted[i//2] for i in range(320))/(5*sum(pattern))
        lo, hi = r["diagnostics"][key]["mean"]
        assert lo <= mean <= hi

bad = dict(obs, positive=dict(obs["positive"], reading=[1.1, 1.2]))
assert monitor.assess(**calibration, readings=bad)["status"] == "incompatible"

# A constant response uses only one pattern. A fully dark input cannot
# support a strict sign even though all illuminated rays would pass.
uniform = Monitor(**dict(design, tiles=[1, 1], angle_panels=1, stack=dict(substrate_n=1)))
assert uniform.recipe()["codes"] == {"positive": (255,)}
dark = dict(positive=dict(gain=[1, 1], offset=[0, 0], reading=[0, 0]))
assert uniform.assess(**calibration, readings=dark)["status"] == "unresolved"
