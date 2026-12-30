"""Two scalar frequencies, exact minimum slope and shared input shifts."""
import numpy as np
from os_photonics.port_exclusion import exclude

x = np.array([[1., 1j]])
y = np.array([[.2, -.2j]])
args = dict(incident=x, outgoing=y, input_radius=[0, 0], output_radius=[0, 0],
            frequency_Hz=[2., 3.], margin=1e-12, modes=[])
for slope in (0., .399, .4, 1.):
    report = exclude(**args, slope_per_Hz=slope)
    assert (report["status"] == "excluded") == (slope < .4)
# Scaling the calibrated input by 1.2 permits slope 1/3.
shared = dict(args, modes=[(.2*x, 0*y)])
assert exclude(**shared, slope_per_Hz=1/3)["status"] == "unresolved"
assert exclude(**shared, slope_per_Hz=.32)["status"] == "excluded"
for bad in [dict(frequency_Hz=[1.]), dict(frequency_Hz=[1., np.nan]),
            dict(slope_per_Hz=-1.), dict(frequency_Hz=None, slope_per_Hz=1.)]:
    with np.testing.assert_raises(ValueError):
        exclude(**dict(args, **bad))

# Four inputs share a large null space. Pair search retains all old candidates.
multi = dict(args, incident=[[1, 2j, 1, 1j]], outgoing=[[0, 0, .3, -.3j]],
             frequency_Hz=[1, 2, 3, 3.01], input_radius=[.01]*4, output_radius=[.01]*4,
             slope_per_Hz=2.)
pair = exclude(**multi, local_pairs=True)
assert pair["status"] == "excluded"
assert pair["witness"]["gap"] >= exclude(**multi)["witness"]["gap"]
