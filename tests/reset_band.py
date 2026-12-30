import numpy as np
from os_photonics.reset_band import clock_band, enclose

table = dict(rates=np.array([1., 2.]), rows=np.array([[1., -1.]]), order=32, source_scale=2.)
args = dict(prepared=table, history=[[0., 1., 1.]], gates=[[.5, 1.], [.5, 0.]],
            offsets_s=[0.], tau_s=[.1, 1.])
a = enclose(**args, panels=1)
b = enclose(**args, panels=8)
assert b["interpolation_K"][1, 0] == 0
assert b["interpolation_K"][0, 0]*64 == a["interpolation_K"][0, 0]
for tau in np.geomspace(.1, 1., 51):
    c = enclose(**dict(args, tau_s=[tau, tau]), panels=1)
    assert np.all(b["lower_K"] <= c["lower_K"]) and np.all(b["upper_K"] >= c["upper_K"])


fixed = clock_band(**args, clock=(1., 1.), clock_panels=1, panels=8)
for key in ("lower_K", "upper_K"):
    np.testing.assert_array_equal(fixed[key], b[key])
v = clock_band(**args, clock=(.8, 1.2), clock_panels=4, panels=8)
for t in np.linspace(.8, 1.2, 18):
    trial = clock_band(**args, clock=(t, t), clock_panels=1, panels=32)
    assert np.all(v["lower_K"] <= trial["lower_K"]) and np.all(v["upper_K"] >= trial["upper_K"])
