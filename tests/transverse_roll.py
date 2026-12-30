"""Exact irregular recovery and independent box corner comparison."""
from itertools import product
import numpy as np
from os_photonics.transverse_roll import fit

angles = [3, 76, 136, 294]
C = np.array([1+2j, 6-3j, 4+.1j])*1e-24


def force(roll):
    z = np.exp(1j*np.deg2rad(roll))
    value = C[0]+C[1]*z+C[2]*z.conj()
    return np.column_stack((value.real, value.imag))


F = force(angles)
err = np.arange(1, 9).reshape(4, 2)*1e-26
args = dict(roll_deg=angles, error_xy_N=err, predict_deg=[22, 243])
out = fit(**args, force_xy_N=F)
np.testing.assert_allclose(out["coefficients_N"], np.column_stack((C.real, C.imag)), rtol=1e-12)
np.testing.assert_allclose(out["predicted_N"], force(args["predict_deg"]), rtol=1e-12)
corners = [fit(**args, force_xy_N=F+np.array(signs).reshape(4, 2)*err)
           for signs in product([-1, 1], repeat=8)]
for value, bound in [("coefficients_N", "coefficient_error_N"), ("predicted_N", "prediction_error_N")]:
    worst = np.max([abs(row[value]-out[value]) for row in corners], axis=0)
    np.testing.assert_allclose(worst, out[bound], rtol=1e-12)
with np.testing.assert_raises(ValueError):
    fit(roll_deg=[0, 180, 360, -180], force_xy_N=F, error_xy_N=err)
