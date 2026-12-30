"""Exact quadratic correlation envelope with rapidly varying phase."""
import numpy as np
from os_photonics.return_fringes import prepare, evaluate

model = prepare(correlations=lambda h:[.4,.01j*h,.03*(h-1)**2], thickness_nm=[1,2],
                rate_rad_nm=1234.,nodes=3)
h = np.linspace(1,2,101)
value = .4-.01*h*np.sin(1234*h)+.03*(h-1)**2*np.cos(2468*h)
np.testing.assert_allclose(evaluate(model,h), value, rtol=0, atol=1e-14)
with np.testing.assert_raises(ValueError):
    evaluate(model,[.99])
