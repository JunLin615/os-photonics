"""Timing tolerance, independent offsets, and nonidentifiability controls."""
from os_photonics.heat_windows import infer

def channel(value, shift=0, error=.0001):
    return dict(phasor_K=[1, 0], frames=[[0, 0, 3+value, error, shift], [.5, .5, 3-value, error, shift]])


base = dict(frequency_Hz=1, real=[.5, 1.5], imag=[0, 0], budget=128)
assert infer(**base, channels=[channel(.75), channel(1.25)])["status"] == "incompatible"
assert infer(**dict(base, budget=1), channels=[channel(.75)])["status"] == "unresolved"
a = infer(**base, channels=[channel(.75)])
assert a["status"] == "witnessed" and a["multiplier"] == [.75, 0]
b = infer(**dict(base, real=[1, 1]), channels=[channel(.5, .2)])
assert b["status"] == "witnessed"
assert max(abs(abs(x)-1/6) for x in b["channels"][0]["shifts_s"]) < 1e-12
assert infer(**dict(base, real=[1, 1]), channels=[channel(1, error=0)])["status"] == "unresolved"
with_shift = channel(.9, .5)
assert infer(**base, channels=[with_shift])["status"] == "witnessed"
