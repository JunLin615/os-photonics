"""Shared response can be incompatible despite separate witnesses."""
from os_photonics.timed_gain import infer

args = dict(frequency_Hz=1, real=[.999, 1.001], imag=[0, 0], eta=[-1, 1], budget=256)


def channel(y):
    return dict(slope=.1, phasor_K=[1, 0], frames=[
        [0, 0, 3+y, .001, .001], [.5, .5, 3-y, .001, .001]])


a, b = channel(.95), channel(1.05)
for v in (a, b):
    assert infer(**args, channels=[v])["status"] == "witnessed"
assert infer(**args, channels=[a, b])["status"] == "incompatible"
assert infer(**dict(args, budget=1), channels=[a])["status"] == "unresolved"
fit = infer(**args, channels=[a], calibrations=[[.1, .95, .0001]])
assert abs(fit["eta"]+.5) < 1e-12
assert infer(**args, channels=[a], calibrations=[[-.1, .95, .0001]])["status"] == "incompatible"
assert infer(**args, channels=[a], calibrations=[[0, .95, .0001]])["boxes"] == 0
