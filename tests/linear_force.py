"""Independent angular integration, parameterization and model guards."""
from copy import deepcopy
from pathlib import Path
import sys

from flint import arb, ctx
from os_photonics.conditional_force import calc, require_uniform_slit
from os_photonics.inverse_force import bound_linear, bound

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
from linear_force import request
from radial_reference import np, reference


q = request()
saved = deepcopy(q)
with ctx.workprec(192):
    probe = deepcopy(q)
    for row in probe["study"]["readings"]:
        row["weight"] = [1, 0]
    x, w = np.polynomial.legendre.leggauss(24)
    for beta in ("-.01", ".01"):
        probe["_tilt"] = arb(beta), arb(0)
        channels = calc(probe, arb(0), [], False)[2]
        actual = np.array([4*complex(v[0]) for v in channels])
        expected = []
        for z in (1j, -1j):
            y = reference(532, 142.08, 0, counter=z, angles_deg=90+.5*x)["amplitude"]
            expected.extend((w*(1+float(beta)*x))@y/2)
        delta = max(abs(actual-expected))
        print(beta, delta)
        assert delta <= 1e-7

    # Vary effective pointing by a/3 per unit slope to keep physical pointing fixed.
    probe["_tilt"] = arb(0), arb(".01")
    velocity = {6: 1, 3: arb(".01")*arb(".5")/(3*arb(".1"))}
    fixed = calc(probe, arb(0), velocity, False)[2]
    assert all(0 in series[2] for series in fixed)

result = bound_linear(**q)
assert result["upper_N"] < arb("-1e-28") < result["full_N"]
assert "prior_projection_N" not in result and "pointing_limit_deg" not in result
zero = dict(q, study=dict(q["study"], slope_error=0))
assert bound_linear(**zero)["upper_N"].overlaps(bound(**zero)["upper_N"])
assert q == saved
for change in (dict(shared_slope=False), dict(slit_phase_rad=".01"),
               dict(slope_error="-1"), dict(slit_slope=1)):
    try:
        bound_linear(**dict(q, study=dict(q["study"], **change)))
    except ValueError:
        pass
    else:
        raise AssertionError("accepted unsupported weighting")
try:
    require_uniform_slit(dict(slit_phase_rad=".01"))
except ValueError:
    pass
else:
    raise AssertionError("uniform witness accepted phase ramp")
