"""Replay a saved synthetic table without OS Optics LC."""
from os_photonics import lc_exchange

one, zero, imaginary = [1, 0], [0, 0], [0, 1]
swap = [[zero, one], [one, zero]]
delay = [[imaginary, zero], [zero, imaginary]]
record = dict(schema="os-photonics/lc-reflection/1", source="synthetic",
              sampling=dict(incident_index=1.7), wavelength_nm=500, levels=[7, 0],
              reflection_xy=[swap, delay])
args = dict(pattern=[[0, 7]], dx_nm=1000, dy_nm=1000, incident_xy=[1, 2j])
request = lc_exchange.outgoing(record, **args)
assert request["ex"] == [[imaginary, [0, 2]]] and request["ey"] == [[[-2, 0], one]]
assert request["n"] == 1.7 and request["wavelength_nm"] == 500
for update in [dict(pattern=[[1]]), dict(pattern=[[False, 7]]), dict(z_nm=-1),
               dict(incident_xy=[[[1, 2]]]), dict(dx_nm=0)]:
    try:
        lc_exchange.outgoing(record, **dict(args, **update))
    except ValueError:
        continue
    raise AssertionError(update)
