"""Check parity, modal selection, scaling and the complete complex field."""
import numpy as np
from os_photonics.vector_shell import solve

args = dict(radius_nm=127, wavelength_nm=532, core=1.49+.02j, counter=.3-.5j,
            spin=-1, irradiance_W_m2=300, order=8, radial=10, polar=16, azimuth=35)


def evaluate(d, expansion):
    return solve(**args, shell_index=lambda p: args["core"]+d*(p[..., 0]**2-p[..., 1]**2),
                 expansion=expansion)


d = .005+.002j
a, b = evaluate(d, 4), evaluate(-d/2, 4)
full = evaluate(d, None)
assert a["iterations"] == 0 and a["relative_change"] is None
assert 0 < a["last_term_relative"] < 1e-7
m = np.concatenate([np.arange(-i, i+1) for i in range(1, args["order"]+1)])
for label in ("U", "V"):
    key = label+"_terms_nm"
    np.testing.assert_allclose(a[key].sum(axis=0), a["radiation"][label+"_nm"], atol=1e-12)
    for i, term in enumerate(a[key]):
        np.testing.assert_allclose(b[key][i], term*(-.5)**i, atol=2e-13)
        allowed = -1+2*np.arange(-i, i+1, 2)
        assert np.linalg.norm(term[~np.isin(m, allowed)]) < 5e-12
np.testing.assert_allclose(a["far_nm"], full["far_nm"], atol=1e-8, rtol=1e-10)
for value in (0, True, 9, 1.2):
    with np.testing.assert_raises(ValueError):
        evaluate(d, value)
with np.testing.assert_raises(ValueError):
    solve(**args, shell_index=lambda p: np.full(p.shape[:2], 4.), expansion=2)

# Replaying a negative-spin object rotation must include the incident
# phase reference. Changing the contrast sign is a 90 degree rotation
# for this order-two profile.
from os_photonics.vector_shell import replay
r = replay(series=a["series"], scale=.5, angle_deg=90)
for key in ("far_nm", "force_N", "torque_vector_Nm", "power_W"):
    x, y = r[key], b[key]
    assert np.linalg.norm(x-y) <= 1e-11*np.linalg.norm(y)
assert "heat_W" not in r
with np.testing.assert_raises(ValueError):
    replay(series=a["series"], scale=1j, angle_deg=0)
