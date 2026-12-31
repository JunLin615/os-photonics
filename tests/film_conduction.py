"""Analytic checks of finite-thickness steady thermal feedback."""
import json
import numpy as np
from os_photonics import film_feedback as ff

# Symmetrically cooled slab, heated uniformly with one watt. Total bulk
# resistance 10 K/W and each face 2 K/W. Average the exact parabola.
options = dict(area_m2=1e-6, conductivity_W_mK=[2], cooling_W_m2K=[5e5, 5e5])
for n in (1, 2, 7):
    slab = [dict(thickness_nm=20000, slices=n)]
    response = ff.conduction(layers=slab, **options)
    x = (np.arange(n)+.5)/n
    power = np.full(n, 1/n)
    matrix = np.array(response["resistance_K_W"])
    np.testing.assert_allclose(matrix, matrix.T)
    np.testing.assert_allclose(matrix@power, 1 + 5*(x-x*x-1/(12*n*n)), atol=1e-13, rtol=0)
    np.testing.assert_allclose(response["face_fractions"]@power, [.5, .5])

# Rear heated film insulated at the back. One watt crosses the perfect
# front sink, 10 K/W front layer and 5 K/W contact. Rear layer 6 K/W.
layers = [dict(thickness_nm=20000), dict(thickness_nm=6000, slices=2)]
params = dict(area_m2=1e-6, conductivity_W_mK=[2, 1], interface_W_m2K=[2e5],
              cooling_W_m2K=[None, 0])
power = np.array([0, .5, .5])
solution = ff.conduction(layers=layers, **params)
rise = solution["resistance_K_W"]@power
np.testing.assert_allclose(rise, [5, 16.25, 17.75])
np.testing.assert_allclose(solution["face_fractions"]@power, [1, 0])
rev = ff.conduction(layers=layers[::-1], **dict(params, conductivity_W_mK=[1, 2],
                                               cooling_W_m2K=[0, None]))
np.testing.assert_allclose(rev["resistance_K_W"]@power[::-1], rise[::-1])
for faces in ([0, 0], [-1, 10]):
    try:
        ff.conduction(layers=layers, **dict(params, cooling_W_m2K=faces))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid bath")

args = ff.example()
exposure = args["exposures"]["part"]
del exposure["resistance_K_W"]
exposure["conduction"] = dict(area_m2=1e-9, conductivity_W_mK=[1], cooling_W_m2K=[None, None])
base = ff.solve(**exposure, process=args["candidates"]["a"])
thick = ff.solve(**exposure, process=args["candidates"]["b"])
matrix = np.array(base["conduction"]["resistance_K_W"])
np.testing.assert_allclose(thick["conduction"]["resistance_K_W"], 2*matrix)
np.testing.assert_allclose(sum(base["face_W"]), sum(base["slice_W"]))
result = json.loads(json.dumps(ff.screen(**args), allow_nan=False))
assert result["status"] == "pass"
assert result["thermal"]["a"]["part"] == base
print(rise, base["face_W"], base["temperature_K"], result["current_hulls_A"])
