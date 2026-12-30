"""Signed initial states and interior material/time perturbations."""
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import track
from os_photonics.memory_band import enclose
from os_photonics.utilities import guide

case = guide("cooling_points")["example"]
case.pop("source")
protocol = {k: np.array(case.pop(k)) for k in ("history", "gates", "offsets_s")}
initial = [-1e-8, 3e-8]
args = dict(prepared=prepare(**case), **protocol, activation_s=4e-9, initial_K=initial,
            conductivity=(.999, 1.001), capacity=(.999, 1.001), clock=(.999, 1.001),
            tau_s=(4.9e-9, 5.1e-9), panels=4, padding_K=1e-18)
box = enclose(**args)
physical = enclose(**args, physical=True)
for f in (.999, 1., 1.0004):
    y = track(**dict(case, conductivity_W_mK=.9997, capacity_J_m3K=1.001e6),
              history=protocol["history"]*[f, f, 1], gates=protocol["gates"]*f,
              offsets_s=protocol["offsets_s"]*f, initial_K=initial, activation_s=4e-9*f,
              tau_s=4.93e-9)["rise_K"]
    assert (box["lower_K"] <= y).all() and (y <= box["upper_K"]).all()
    assert (physical["lower_K"] <= y).all() and (y <= physical["upper_K"]).all()
for bad in [dict(activation_s=0), dict(capacity=(1., .5)), dict(panels=0)]:
    with np.testing.assert_raises(ValueError):
        enclose(**dict(args, **bad))
